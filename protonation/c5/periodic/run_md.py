"""Run CP2K with a persistent periodic GFN2-xTB calculator over a Unix socket."""

import ctypes as ct
import os
import shutil
import socket
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path

BOHR = 0.529177210903
NUMBERS = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Cl": 17}


class PeriodicCalculator:
    def __init__(self, names, xyz, lattice):
        library = os.getenv("TBLITE_LIBRARY", "libtblite.so.0")
        self.lib = ct.CDLL(str(library))
        p, i, d = ct.c_void_p, ct.c_int, ct.c_double
        dp, ip = ct.POINTER(d), ct.POINTER(i)
        signatures = {
            "new_error": (p, []),
            "new_context": (p, []),
            "new_result": (p, []),
            "get_version": (i, []),
            "new_structure": (p, [p, i, ip, dp, dp, ip, dp, ct.POINTER(ct.c_bool)]),
            "new_gfn2_calculator": (p, [p, p, p]),
            "set_calculator_mixer_damping": (None, [p, p, d]),
            "set_calculator_accuracy": (None, [p, p, d]),
            "set_calculator_max_iter": (None, [p, p, i]),
            "set_context_verbosity": (None, [p, i]),
            "check_error": (i, [p]),
            "check_context": (i, [p]),
            "get_error": (None, [p, ct.c_char_p, ip]),
            "get_context_error": (None, [p, ct.c_char_p, ip]),
            "update_structure_geometry": (None, [p, p, dp, dp]),
            "get_singlepoint": (None, [p, p, p, p]),
            "get_result_energy": (None, [p, p, dp]),
            "get_result_gradient": (None, [p, p, dp]),
            "get_result_virial": (None, [p, p, dp]),
        }
        for name, (returns, args) in signatures.items():
            func = getattr(self.lib, "tblite_" + name)
            func.argtypes, func.restype = args, returns
            setattr(self, name, func)
        if self.get_version() != 800:
            raise ValueError("Expected tblite 0.8.0")
        self.n = len(names)
        self.positions = d * (3 * self.n)
        self.err, self.ctx, self.res = (
            self.new_error(),
            self.new_context(),
            self.new_result(),
        )
        self.set_context_verbosity(self.ctx, 1)
        self.mol = self.new_structure(
            self.err,
            self.n,
            (i * self.n)(*[NUMBERS[name] for name in names]),
            self.positions(*xyz),
            ct.byref(d(0)),
            ct.byref(i(0)),
            (d * 9)(*lattice),
            (ct.c_bool * 3)(True, True, True),
        )
        self.check()
        self.calc = self.new_gfn2_calculator(self.ctx, self.mol, None)
        self.check()
        self.set_calculator_accuracy(self.ctx, self.calc, 0.1)
        self.set_calculator_max_iter(self.ctx, self.calc, 180)
        self.check()

    def check(self):
        for handle, status, message in [
            (self.err, self.check_error, self.get_error),
            (self.ctx, self.check_context, self.get_context_error),
        ]:
            if status(handle):
                buf = ct.create_string_buffer(1024)
                message(handle, buf, ct.byref(ct.c_int(len(buf))))
                raise RuntimeError(buf.value.decode(errors="replace"))

    def evaluate(self, xyz):
        if len(xyz) != 3 * self.n:
            raise ValueError("Incomplete coordinates")
        self.update_structure_geometry(self.err, self.mol, self.positions(*xyz), None)
        self.check()
        self.get_singlepoint(self.ctx, self.mol, self.calc, self.res)
        self.check()
        energy, gradient = ct.c_double(), self.positions()
        self.get_result_energy(self.err, self.res, ct.byref(energy))
        self.get_result_gradient(self.err, self.res, gradient)
        self.check()
        return energy.value, [-v for v in gradient]


HEADER = 12


def read_exact(conn, n):
    blocks = bytearray()
    while len(blocks) < n:
        part = conn.recv(n - len(blocks))
        if not part:
            raise ConnectionError("CP2K closed the connection")
        blocks.extend(part)
    return bytes(blocks)


def serve(conn, names, edge):
    calc = None
    payload = None
    received = 0
    while True:
        command = read_exact(conn, HEADER).decode("ascii").strip()
        if command == "STATUS":
            reply = "HAVEDATA" if payload is not None else "READY"
            conn.sendall(reply.ljust(HEADER).encode("ascii"))
        elif command == "POSDATA" and payload is None:
            cell = struct.unpack("=9d", read_exact(conn, 72))
            inv_cell = struct.unpack("=9d", read_exact(conn, 72))
            n = struct.unpack("=i", read_exact(conn, 4))[0]
            if n != len(names):
                raise ValueError(f"Atom count mismatch: {n}")
            for j in range(9):
                a, b = (edge / BOHR, BOHR / edge) if j % 4 == 0 else (0.0, 0.0)
                if abs(a - cell[j]) > 1e-6 or abs(b - inv_cell[j]) > 1e-8:
                    raise ValueError("This runner expects the fixed cubic project cell")
            xyz = struct.unpack(f"={3 * n}d", read_exact(conn, 24 * n))
            if calc is None:
                calc = PeriodicCalculator(names, xyz, cell)
            t = time.monotonic()
            energy, force = calc.evaluate(xyz)
            strain = (ct.c_double * 9)()
            calc.get_result_virial(calc.err, calc.res, strain)
            calc.check()
            # i-PI uses negative strain derivatives for the configurational virial.
            payload = (
                struct.pack("=di", energy, n)
                + struct.pack(f"={3 * n}d", *force)
                + struct.pack("=9di", *[-s for s in strain], 0)
            )
            print(
                f"force {received} {energy:.12f} Eh {time.monotonic() - t:.2f} s",
                flush=True,
            )
            received += 1
        elif command == "GETFORCE" and payload is not None:
            conn.sendall(b"FORCEREADY".ljust(HEADER) + payload)
            payload = None
        elif command == "EXIT" and payload is None and received:
            return
        else:
            raise RuntimeError(f"Unexpected i-PI message {command!r}")


def run(source, destination):
    destination.mkdir(parents=True, exist_ok=False)
    geom = destination / "geometry.xyz"
    shutil.copyfile(source / "geometry.xyz", geom)
    names = [row.split()[0] for row in geom.read_text().splitlines()[2:]]
    template = (source / "md.inp").read_text()
    if template.count("SOCKET_DIR") != 1:
        raise ValueError("Missing or repeated socket placeholder")
    env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2")
    with tempfile.TemporaryDirectory(dir="/tmp", prefix="c5-") as private:
        (destination / "md.inp").write_text(
            template.replace("SOCKET_DIR", Path(private).name)
        )
        address = Path(private) / "cp2k_tblite"
        command = [os.getenv("CP2K_BIN", "cp2k.psmp"), "-i", "md.inp", "-o", "cp2k.out"]
        proc = subprocess.Popen(command, cwd=destination, env=env)
        try:
            until = time.monotonic() + 120
            while not address.exists():
                if proc.poll() is not None or time.monotonic() > until:
                    raise RuntimeError("CP2K did not open the socket")
                time.sleep(0.1)
            with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as conn:
                conn.connect(str(address))
                serve(conn, names, 18.5)
            if proc.wait(timeout=120):
                raise RuntimeError("CP2K failed")
        finally:
            if proc.poll() is None:
                proc.terminate()
                proc.wait(timeout=30)
    if "PROGRAM ENDED AT" not in (destination / "cp2k.out").read_text():
        raise ValueError("Incomplete trajectory")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Pass the packing directory and a new output directory")
    run(Path(sys.argv[1]), Path(sys.argv[2]))
