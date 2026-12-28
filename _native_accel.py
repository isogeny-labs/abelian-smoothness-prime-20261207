"""Zero-dependency ctypes loader and batch wrappers for the native Rust kernel.

Automatically locates or builds `libabelian_smoothness_prime` into a minimal
gitignored `.rust-cache/` directory when `cargo` is available, and falls back
cleanly to pure Python if `cargo` is unavailable or `ABELIAN_SMOOTHNESS_DISABLE_RUST=1`.
"""

from __future__ import annotations

from array import array
import ctypes
import os
from pathlib import Path
import shutil
import subprocess
import sys

BIG_BYTE_LEN = 80
U64_MAX = (1 << 64) - 1
BIG_MAX = (1 << (BIG_BYTE_LEN * 8)) - 1


def _lib_filename() -> str:
    if sys.platform == "darwin":
        return "libabelian_smoothness_prime.dylib"
    if os.name == "nt":
        return "abelian_smoothness_prime.dll"
    return "libabelian_smoothness_prime.so"


def _source_mtime(repo_dir: Path) -> float:
    mtimes = []
    for rel in ("Cargo.toml", "src/lib.rs"):
        p = repo_dir / rel
        if p.exists():
            mtimes.append(p.stat().st_mtime)
    return max(mtimes) if mtimes else 0.0


def _locate_or_build_cdylib() -> Path | None:
    if os.environ.get("ABELIAN_SMOOTHNESS_DISABLE_RUST") in ("1", "true", "TRUE"):
        return None
    explicit = os.environ.get("ABELIAN_SMOOTHNESS_LIB")
    if explicit:
        p = Path(explicit)
        return p if p.is_file() else None

    repo_dir = Path(__file__).resolve().parent
    cargo_toml = repo_dir / "Cargo.toml"
    lib_rs = repo_dir / "src" / "lib.rs"
    if not (cargo_toml.is_file() and lib_rs.is_file()):
        return None

    lib_name = _lib_filename()
    src_mtime = _source_mtime(repo_dir)

    # 1. Check CARGO_TARGET_DIR/release if already built and fresh
    env_target = os.environ.get("CARGO_TARGET_DIR")
    if env_target:
        cand = Path(env_target) / "release" / lib_name
        if cand.is_file() and cand.stat().st_mtime >= src_mtime:
            return cand

    # 2. Check minimal .rust-cache/<lib_name>
    cache_dir = repo_dir / ".rust-cache"
    cached_lib = cache_dir / lib_name
    if cached_lib.is_file() and cached_lib.stat().st_mtime >= src_mtime:
        return cached_lib

    # 3. Auto-build via cargo if available, keeping only the ~400 KB shared library
    cargo_bin = shutil.which("cargo")
    if not cargo_bin:
        for extra in (Path.home() / ".cargo" / "bin" / "cargo", Path("/opt/homebrew/bin/cargo")):
            if extra.is_file():
                cargo_bin = str(extra)
                break
    if not cargo_bin:
        return None

    build_dir = Path(env_target) if env_target else (cache_dir / "_build")
    env = os.environ.copy()
    env["CARGO_TARGET_DIR"] = str(build_dir)
    env["CARGO_INCREMENTAL"] = "0"
    env["CARGO_PROFILE_DEV_DEBUG"] = "0"
    try:
        cache_dir.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            [cargo_bin, "build", "--release", "--lib", "--quiet"],
            cwd=str(repo_dir),
            env=env,
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        built = build_dir / "release" / lib_name
        if not built.is_file():
            return None
        if not env_target:
            tmp_dest = cache_dir / f".tmp.{os.getpid()}.{lib_name}"
            shutil.copy2(built, tmp_dest)
            os.replace(tmp_dest, cached_lib)
            shutil.rmtree(build_dir, ignore_errors=True)
            return cached_lib
        return built
    except Exception:
        if not env_target:
            shutil.rmtree(cache_dir / "_build", ignore_errors=True)
        return None


class _NativeKernel:
    def __init__(self, lib: ctypes.CDLL) -> None:
        self.lib = lib

        lib.asp_is_prime_u64.argtypes = [ctypes.c_uint64]
        lib.asp_is_prime_u64.restype = ctypes.c_uint8

        lib.asp_is_b_smooth_u64.argtypes = [ctypes.c_uint64, ctypes.c_uint64]
        lib.asp_is_b_smooth_u64.restype = ctypes.c_uint8

        lib.asp_is_b_smooth_batch_u64.argtypes = [
            ctypes.c_void_p,
            ctypes.c_void_p,
            ctypes.c_size_t,
            ctypes.c_void_p,
        ]
        lib.asp_is_b_smooth_batch_u64.restype = None

        lib.asp_factor_u64.argtypes = [
            ctypes.c_uint64,
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.POINTER(ctypes.c_uint32),
        ]
        lib.asp_factor_u64.restype = ctypes.c_size_t

        lib.asp_smooth_factors_u64.argtypes = [
            ctypes.c_uint64,
            ctypes.c_uint64,
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.c_size_t,
        ]
        lib.asp_smooth_factors_u64.restype = ctypes.c_ssize_t

        lib.asp_factor_batch_max_res_u64.argtypes = [
            ctypes.c_void_p,
            ctypes.c_size_t,
            ctypes.c_uint64,
            ctypes.c_void_p,
            ctypes.c_void_p,
        ]
        lib.asp_factor_batch_max_res_u64.restype = ctypes.c_uint8

        lib.asp_cornacchia_cm_norm_u64.argtypes = [
            ctypes.c_uint64,
            ctypes.c_uint64,
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.POINTER(ctypes.c_uint64),
        ]
        lib.asp_cornacchia_cm_norm_u64.restype = ctypes.c_uint8

        lib.asp_miller_rabin_big.argtypes = [
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_uint32,
        ]
        lib.asp_miller_rabin_big.restype = ctypes.c_uint8

        lib.asp_lucas_v_mod_big.argtypes = [
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
        ]
        lib.asp_lucas_v_mod_big.restype = ctypes.c_uint8

        lib.asp_verify_pplus1_lucas_big.argtypes = [
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_void_p,
            ctypes.c_size_t,
        ]
        lib.asp_verify_pplus1_lucas_big.restype = ctypes.c_uint8

        lib.asp_ec_mul_big.argtypes = [
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_char_p,
        ]
        lib.asp_ec_mul_big.restype = ctypes.c_int32

        lib.asp_ec_bsgs_big.argtypes = [
            ctypes.c_uint8,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_uint8,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_uint64,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.POINTER(ctypes.c_uint64),
        ]
        lib.asp_ec_bsgs_big.restype = ctypes.c_uint8

        lib.asp_ec_has_full_order_big.argtypes = [
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_void_p,
            ctypes.c_void_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
        ]
        lib.asp_ec_has_full_order_big.restype = ctypes.c_uint8

        lib.asp_ec_pohlig_hellman_residues_big.argtypes = [
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_void_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_char_p,
            ctypes.c_size_t,
            ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_uint64),
        ]
        lib.asp_ec_pohlig_hellman_residues_big.restype = ctypes.c_uint8

        lib.asp_chebyshev_table.argtypes = [
            ctypes.c_uint64,
            ctypes.c_uint32,
            ctypes.c_void_p,
        ]
        lib.asp_chebyshev_table.restype = None

        lib.asp_torus_semaev_case.argtypes = [
            ctypes.c_uint32,
            ctypes.c_uint32,
            ctypes.c_uint32,
            ctypes.c_void_p,
        ]
        lib.asp_torus_semaev_case.restype = None

    def is_prime_u64(self, n: int) -> bool:
        return bool(self.lib.asp_is_prime_u64(n))

    def is_b_smooth_u64(self, n: int, b: int) -> bool:
        return bool(self.lib.asp_is_b_smooth_u64(n, b))

    def is_b_smooth_batch_u64(self, ns: list[int], bs: list[int]) -> bytes:
        count = len(ns)
        if count == 0:
            return b""
        arr_n = array("Q", ns)
        arr_b = array("Q", bs)
        out = ctypes.create_string_buffer(count)
        self.lib.asp_is_b_smooth_batch_u64(
            arr_n.buffer_info()[0],
            arr_b.buffer_info()[0],
            count,
            ctypes.addressof(out),
        )
        return out.raw

    def factor_u64(self, n: int) -> dict[int, int]:
        p_buf = (ctypes.c_uint64 * 16)()
        e_buf = (ctypes.c_uint32 * 16)()
        cnt = self.lib.asp_factor_u64(n, p_buf, e_buf)
        return {int(p_buf[i]): int(e_buf[i]) for i in range(cnt)}

    def smooth_factors_u64(self, n: int, b: int) -> list[int]:
        if n <= 1:
            return []
        buf = (ctypes.c_uint64 * 64)()
        cnt = self.lib.asp_smooth_factors_u64(n, b, buf, 64)
        if cnt < 0:
            return [n]
        return [int(buf[i]) for i in range(cnt)]

    def factor_batch_max_res_u64(
        self, vs: list[int], res_cutoff: int = 5000
    ) -> tuple[list[int], list[int]]:
        count = len(vs)
        if count == 0:
            return [], []
        arr_v = array("Q", vs)
        arr_max = array("Q", [0]) * count
        arr_res = array("Q", [0]) * count
        ok = self.lib.asp_factor_batch_max_res_u64(
            arr_v.buffer_info()[0],
            count,
            res_cutoff,
            arr_max.buffer_info()[0],
            arr_res.buffer_info()[0],
        )
        if not ok:
            raise AssertionError("native batch factorization certificate check failed")
        return arr_max.tolist(), arr_res.tolist()

    def cornacchia_cm_norm_u64(self, d_abs: int, p: int) -> tuple[int, int] | None:
        t_out = ctypes.c_uint64()
        v_out = ctypes.c_uint64()
        ok = self.lib.asp_cornacchia_cm_norm_u64(
            d_abs, p, ctypes.byref(t_out), ctypes.byref(v_out)
        )
        return (int(t_out.value), int(v_out.value)) if ok else None

    def miller_rabin_big(self, n: int, witnesses: int = 16) -> bool:
        b = _to_le(n)
        return bool(self.lib.asp_miller_rabin_big(b, len(b), witnesses))

    def lucas_v_mod_big(self, p_trace: int, k: int, modulus: int) -> int:
        pb = _to_le(p_trace % modulus)
        kb = _to_le(k)
        nb = _to_le(modulus)
        out = ctypes.create_string_buffer(BIG_BYTE_LEN)
        ok = self.lib.asp_lucas_v_mod_big(pb, len(pb), kb, len(kb), nb, len(nb), out)
        if not ok:
            raise ValueError("asp_lucas_v_mod_big requires odd modulus > 1 <= 640 bits")
        return int.from_bytes(out.raw, "little")

    def verify_pplus1_lucas_big(
        self, p: int, items: list[tuple[int, int]]
    ) -> bool:
        pb = _to_le(p)
        n_fac = len(items)
        fac_buf = bytearray(n_fac * BIG_BYTE_LEN)
        exp_arr = array("I", (e for _, e in items))
        for i, (q, _) in enumerate(items):
            fac_buf[i * BIG_BYTE_LEN : (i + 1) * BIG_BYTE_LEN] = q.to_bytes(
                BIG_BYTE_LEN, "little"
            )
        return bool(
            self.lib.asp_verify_pplus1_lucas_big(
                pb,
                len(pb),
                bytes(fac_buf),
                exp_arr.buffer_info()[0] if n_fac else 0,
                n_fac,
            )
        )

    def ec_mul_big(
        self, k: int, pt: tuple[int, int] | None, p: int, a: int = 1
    ) -> tuple[int, int] | None:
        if pt is None or k == 0:
            return None
        kb = _to_le(k)
        pxb = _to_le(pt[0] % p)
        pyb = _to_le(pt[1] % p)
        pb = _to_le(p)
        ab = _to_le(a % p)
        rx = ctypes.create_string_buffer(BIG_BYTE_LEN)
        ry = ctypes.create_string_buffer(BIG_BYTE_LEN)
        rc = self.lib.asp_ec_mul_big(
            kb, len(kb), pxb, len(pxb), pyb, len(pyb), pb, len(pb), ab, len(ab), rx, ry
        )
        if rc < 0:
            raise ValueError("asp_ec_mul_big input out of U640 range")
        if rc == 0:
            return None
        return (int.from_bytes(rx.raw, "little"), int.from_bytes(ry.raw, "little"))

    def ec_bsgs_big(
        self,
        P: tuple[int, int] | None,
        Q: tuple[int, int] | None,
        order: int,
        p: int,
        a: int = 1,
    ) -> int:
        p_inf = 1 if P is None else 0
        q_inf = 1 if Q is None else 0
        pxb = b"" if P is None else _to_le(P[0] % p)
        pyb = b"" if P is None else _to_le(P[1] % p)
        qxb = b"" if Q is None else _to_le(Q[0] % p)
        qyb = b"" if Q is None else _to_le(Q[1] % p)
        pb = _to_le(p)
        ab = _to_le(a % p)
        x_out = ctypes.c_uint64()
        ok = self.lib.asp_ec_bsgs_big(
            p_inf,
            pxb,
            len(pxb),
            pyb,
            len(pyb),
            q_inf,
            qxb,
            len(qxb),
            qyb,
            len(qyb),
            order,
            pb,
            len(pb),
            ab,
            len(ab),
            ctypes.byref(x_out),
        )
        if not ok:
            raise ValueError("BSGS did not find a logarithm")
        return int(x_out.value)

    def ec_has_full_order_big(
        self,
        pt: tuple[int, int],
        factors: list[tuple[int, int]],
        p: int,
        a: int = 1,
    ) -> bool:
        pxb = _to_le(pt[0] % p)
        pyb = _to_le(pt[1] % p)
        pb = _to_le(p)
        ab = _to_le(a % p)
        qs = array("Q", (q for q, _ in factors))
        exps = array("I", (e for _, e in factors))
        return bool(
            self.lib.asp_ec_has_full_order_big(
                pxb,
                len(pxb),
                pyb,
                len(pyb),
                qs.buffer_info()[0],
                exps.buffer_info()[0],
                len(factors),
                pb,
                len(pb),
                ab,
                len(ab),
            )
        )

    def ec_pohlig_hellman_residues_big(
        self,
        G: tuple[int, int],
        Q: tuple[int, int],
        moduli: list[int],
        p: int,
        a: int = 1,
    ) -> tuple[list[int], int]:
        gxb = _to_le(G[0] % p)
        gyb = _to_le(G[1] % p)
        qxb = _to_le(Q[0] % p)
        qyb = _to_le(Q[1] % p)
        pb = _to_le(p)
        ab = _to_le(a % p)
        mod_arr = array("Q", moduli)
        res_arr = array("Q", [0]) * len(moduli)
        slots = ctypes.c_uint64()
        ok = self.lib.asp_ec_pohlig_hellman_residues_big(
            gxb,
            len(gxb),
            gyb,
            len(gyb),
            qxb,
            len(qxb),
            qyb,
            len(qyb),
            mod_arr.buffer_info()[0],
            len(moduli),
            pb,
            len(pb),
            ab,
            len(ab),
            res_arr.buffer_info()[0],
            ctypes.byref(slots),
        )
        if not ok:
            raise ValueError("Pohlig-Hellman failed in native kernel")
        return res_arr.tolist(), int(slots.value)

    def chebyshev_table(self, n: int, p: int) -> list[int]:
        arr = array("I", [0]) * p
        self.lib.asp_chebyshev_table(n, p, arr.buffer_info()[0])
        return arr.tolist()

    def torus_semaev_case(self, p: int, n: int, x: int) -> tuple[int, ...]:
        arr = array("I", [0]) * 16
        self.lib.asp_torus_semaev_case(p, n, x, arr.buffer_info()[0])
        return tuple(arr.tolist())


def _to_le(v: int) -> bytes:
    if v == 0:
        return b"\x00"
    nbytes = (v.bit_length() + 7) >> 3
    return v.to_bytes(nbytes, "little")


def _load_kernel() -> _NativeKernel | None:
    path = _locate_or_build_cdylib()
    if path is None:
        return None
    try:
        return _NativeKernel(ctypes.CDLL(str(path)))
    except Exception:
        return None


NATIVE: _NativeKernel | None = _load_kernel()
