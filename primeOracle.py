#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import os
import struct
from array import array
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter


WHEEL_M = 30
WHEEL_PRIMES = (2, 3, 5)

ZERO_BLOCK_SIZE = 8 * 1024 * 1024
_ZERO_BLOCK = bytearray(ZERO_BLOCK_SIZE)
_ZERO_VIEW = memoryview(_ZERO_BLOCK)

MAGIC = b"DPRHBIN1"
SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_OUTPUT_NAME = "primeOracle.bin"

_ALLOWED_K_RESIDUES_BY_CMOD30 = tuple(
    tuple(
        r for r in range(WHEEL_M)
        if math.gcd((c_mod - r) % WHEEL_M, WHEEL_M) == 1
    )
    for c_mod in range(WHEEL_M)
)

Lane = tuple[int, int, bytearray]
#      residue, first_k, alive

_WORKER_DIVISORS: array | None = None
_WORKER_INV30S: array | None = None
_WORKER_C = 0
_WORKER_K_MIN = 0
_WORKER_K_MAX = 0
_WORKER_R = 0


def is_prime_small(n: int) -> bool:
    if n < 2:
        return False
    if n == 2:
        return True
    if n % 2 == 0:
        return False

    root = math.isqrt(n)

    for d in range(3, root + 1, 2):
        if n % d == 0:
            return False

    return True


def next_prime_at_least(n: int) -> int:
    if n <= 2:
        return 2

    if n % 2 == 0:
        n += 1

    while not is_prime_small(n):
        n += 2

    return n


def double_power(p: int) -> int:
    return 1 << (p + 1)


def choose_center_above(r: int) -> tuple[int, int]:
    min_p = max(2, r.bit_length() - 1)
    p = next_prime_at_least(min_p)
    return p, double_power(p)


class DivisorWaveCache:
    __slots__ = ("limit", "divisors", "inv30")

    def __init__(self) -> None:
        self.limit = 0
        self.divisors = array("Q")
        self.inv30 = array("Q")

    def ensure(self, limit: int) -> None:
        if limit <= self.limit:
            return

        if limit < 7:
            self.limit = limit
            self.divisors = array("Q")
            self.inv30 = array("Q")
            return

        sieve = bytearray(b"\x01") * (limit + 1)
        sieve[0:2] = b"\x00\x00"

        root = math.isqrt(limit)

        for i in range(2, root + 1):
            if sieve[i]:
                start = i * i
                sieve[start:limit + 1:i] = b"\x00" * (((limit - start) // i) + 1)

        divisors = array("Q")
        inv30 = array("Q")

        append_d = divisors.append
        append_inv = inv30.append

        for d in range(7, limit + 1, 2):
            if sieve[d]:
                append_d(d)
                append_inv(pow(WHEEL_M, -1, d))

        self.limit = limit
        self.divisors = divisors
        self.inv30 = inv30


def build_dprh_lanes(c: int, k_min: int, k_max: int) -> list[Lane]:
    lanes: list[Lane] = []
    append = lanes.append

    for residue in _ALLOWED_K_RESIDUES_BY_CMOD30[c % WHEEL_M]:
        first_k = k_min + ((residue - k_min) % WHEEL_M)

        if first_k <= k_max:
            count = ((k_max - first_k) // WHEEL_M) + 1
            append((residue, first_k, bytearray(b"\x01") * count))

    return lanes


def clear_strided_zero(
    alive: bytearray,
    start_j: int,
    limit_j: int,
    step: int,
) -> None:
    remaining = ((limit_j - start_j) // step) + 1
    j = start_j

    zero_view = _ZERO_VIEW
    cap = ZERO_BLOCK_SIZE

    while remaining > 0:
        take = cap if remaining > cap else remaining
        stop = j + step * take

        alive[j:stop:step] = zero_view[:take]

        j = stop
        remaining -= take


def _apply_dprh_waves_to_lane(
    alive: bytearray,
    first_k: int,
    c: int,
    k_min: int,
    k_max: int,
    divisor_limit: int,
    divisors: array,
    inv30s: array,
) -> None:
    for idx, d in enumerate(divisors):
        if d > divisor_limit:
            break

        stop = c - (d * d)

        if stop > k_max:
            stop = k_max

        if stop < k_min:
            continue

        if stop < first_k:
            continue

        c_mod_d = c % d
        limit_j = (stop - first_k) // WHEEL_M
        last_j = len(alive) - 1

        if limit_j > last_j:
            limit_j = last_j

        phase_j = ((c_mod_d - (first_k % d)) * inv30s[idx]) % d

        if phase_j <= limit_j:
            clear_strided_zero(
                alive=alive,
                start_j=phase_j,
                limit_j=limit_j,
                step=d,
            )


def apply_dprh_waves(
    lanes: list[Lane],
    c: int,
    k_min: int,
    k_max: int,
    r: int,
    wave_cache: DivisorWaveCache,
) -> None:
    divisor_limit = math.isqrt(r)
    wave_cache.ensure(divisor_limit)

    divisors = wave_cache.divisors
    inv30s = wave_cache.inv30

    for _residue, first_k, alive in lanes:
        _apply_dprh_waves_to_lane(
            alive=alive,
            first_k=first_k,
            c=c,
            k_min=k_min,
            k_max=k_max,
            divisor_limit=divisor_limit,
            divisors=divisors,
            inv30s=inv30s,
        )


def _init_lane_worker(
    divisors: array,
    inv30s: array,
    c: int,
    k_min: int,
    k_max: int,
    r: int,
) -> None:
    global _WORKER_DIVISORS, _WORKER_INV30S
    global _WORKER_C, _WORKER_K_MIN, _WORKER_K_MAX, _WORKER_R

    _WORKER_DIVISORS = divisors
    _WORKER_INV30S = inv30s
    _WORKER_C = c
    _WORKER_K_MIN = k_min
    _WORKER_K_MAX = k_max
    _WORKER_R = r


def _apply_dprh_waves_worker(lane: Lane) -> Lane:
    if _WORKER_DIVISORS is None or _WORKER_INV30S is None:
        raise RuntimeError("worker state was not initialized")

    _residue, first_k, alive = lane

    _apply_dprh_waves_to_lane(
        alive=alive,
        first_k=first_k,
        c=_WORKER_C,
        k_min=_WORKER_K_MIN,
        k_max=_WORKER_K_MAX,
        divisor_limit=math.isqrt(_WORKER_R),
        divisors=_WORKER_DIVISORS,
        inv30s=_WORKER_INV30S,
    )

    return lane


def apply_dprh_waves_parallel(
    lanes: list[Lane],
    c: int,
    k_min: int,
    k_max: int,
    r: int,
    wave_cache: DivisorWaveCache,
    workers: int | None = None,
) -> None:
    if len(lanes) <= 1:
        apply_dprh_waves(
            lanes=lanes,
            c=c,
            k_min=k_min,
            k_max=k_max,
            r=r,
            wave_cache=wave_cache,
        )
        return

    if workers is None:
        workers = os.cpu_count() or 1

    workers = max(1, min(workers, len(lanes)))

    if workers == 1:
        apply_dprh_waves(
            lanes=lanes,
            c=c,
            k_min=k_min,
            k_max=k_max,
            r=r,
            wave_cache=wave_cache,
        )
        return

    divisor_limit = math.isqrt(r)
    wave_cache.ensure(divisor_limit)

    with ProcessPoolExecutor(
        max_workers=workers,
        initializer=_init_lane_worker,
        initargs=(
            wave_cache.divisors,
            wave_cache.inv30,
            c,
            k_min,
            k_max,
            r,
        ),
    ) as executor:
        updated_lanes = list(executor.map(_apply_dprh_waves_worker, lanes, chunksize=1))

    lanes[:] = updated_lanes


def first_alive_index(alive: bytearray) -> int:
    return alive.find(b"\x01")


def count_and_last_from_lanes(
    l: int,
    r: int,
    c: int,
    lanes: list[Lane],
) -> tuple[int, int | None]:
    count = 0
    last_prime: int | None = None

    for q in WHEEL_PRIMES:
        if l <= q <= r:
            count += 1
            last_prime = q

    min_k: int | None = None

    for _residue, first_k, alive in lanes:
        count += alive.count(1)

        j = first_alive_index(alive)

        if j >= 0:
            k = first_k + j * WHEEL_M

            if min_k is None or k < min_k:
                min_k = k

    if min_k is not None:
        candidate = c - min_k

        if last_prime is None or candidate > last_prime:
            last_prime = candidate

    return count, last_prime


def write_u128_as_two_u64(f, value: int) -> None:
    lo = value & ((1 << 64) - 1)
    hi = value >> 64

    if hi >= (1 << 64):
        raise OverflowError("value too large for 128-bit header field")

    f.write(struct.pack("<QQ", lo, hi))


def write_mask_file(
    path: str | Path,
    l: int,
    r: int,
    c: int,
    lanes: list[Lane],
) -> int:
    """
    Write DPRH byte-mask file.

    Returns bytes written.
    """
    bytes_written = 0
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with open(path, "wb") as f:
        f.write(MAGIC)
        bytes_written += len(MAGIC)

        # Header:
        # magic already written
        # L, R as u64
        # C as u128 split lo/hi
        # M as u32
        # lane_count as u32
        f.write(struct.pack("<QQ", l, r))
        bytes_written += 16

        before = f.tell()
        write_u128_as_two_u64(f, c)
        bytes_written += f.tell() - before

        f.write(struct.pack("<II", WHEEL_M, len(lanes)))
        bytes_written += 8

        for residue, first_k, alive in lanes:
            count = len(alive)

            # Lane header:
            # residue u32
            # reserved u32
            # first_k u128
            # count u64
            f.write(struct.pack("<II", residue, 0))
            bytes_written += 8

            before = f.tell()
            write_u128_as_two_u64(f, first_k)
            bytes_written += f.tell() - before

            f.write(struct.pack("<Q", count))
            bytes_written += 8

            # Payload:
            # raw byte mask, one byte per lane position.
            f.write(alive)
            bytes_written += count

    return bytes_written


def resolve_output_path(output_path: str | Path | None) -> Path:
    if output_path is None:
        path = SCRIPT_DIR / DEFAULT_OUTPUT_NAME
    else:
        path = Path(output_path).expanduser()
        if not path.is_absolute():
            path = SCRIPT_DIR / path

    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def dprh_binary_mask_out(
    l: int,
    r: int,
    output_path: str | Path,
    wave_cache: DivisorWaveCache | None = None,
    workers: int | None = None,
) -> dict[str, int | float | None]:
    """
    DPRH Binary Mask Out.

    Produces a binary byte-mask file where:
        1 = survivor / prime candidate
        0 = composite touched by a divisor wave

    Returns:
        count
        last_prime
        bytes_written
        elapsed_ms
    """
    if r < 2 or l > r:
        return {
            "count": 0,
            "last_prime": None,
            "bytes_written": 0,
            "elapsed_ms": 0.0,
        }

    if l < 2:
        l = 2

    if wave_cache is None:
        wave_cache = DivisorWaveCache()

    start_time = perf_counter()

    _, c = choose_center_above(r)

    k_min = c - r
    k_max = c - l

    lanes = build_dprh_lanes(c, k_min, k_max)

    apply_dprh_waves_parallel(
        lanes=lanes,
        c=c,
        k_min=k_min,
        k_max=k_max,
        r=r,
        wave_cache=wave_cache,
        workers=workers,
    )

    count, last_prime = count_and_last_from_lanes(
        l=l,
        r=r,
        c=c,
        lanes=lanes,
    )

    bytes_written = write_mask_file(
        path=output_path,
        l=l,
        r=r,
        c=c,
        lanes=lanes,
    )

    elapsed_ms = (perf_counter() - start_time) * 1000.0

    return {
        "count": count,
        "last_prime": last_prime,
        "bytes_written": bytes_written,
        "elapsed_ms": elapsed_ms,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="DPRH Binary Mask Out: output wave-cancelled prime field as a binary byte mask."
    )

    parser.add_argument("L", type=int)
    parser.add_argument("R", type=int)
    parser.add_argument(
        "--out",
        default=DEFAULT_OUTPUT_NAME,
        help=(
            "Output file name or path. Relative paths are resolved against "
            "the repository directory."
        ),
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=None,
        help=(
            "Number of CPU worker processes to use. Defaults to all "
            "available cores, capped at the number of active wheel lanes."
        ),
    )

    args = parser.parse_args()

    output_path = resolve_output_path(args.out)

    result = dprh_binary_mask_out(
        args.L,
        args.R,
        output_path=output_path,
        workers=args.workers,
    )

    print(f"range         = [{args.L:,}, {args.R:,}]")
    print(f"count         = {result['count']:,}")

    if result["last_prime"] is None:
        print("last_prime    = None")
    else:
        print(f"last_prime    = {result['last_prime']:,}")

    print(f"bytes_written = {result['bytes_written']:,}")
    print(f"time          = {result['elapsed_ms']:,.3f} ms")
    print(f"output        = {output_path}")


if __name__ == "__main__":
    main()
