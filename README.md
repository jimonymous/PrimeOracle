# PrimeOracle
Generates a prime/composite field over a finite interval, not as a list of primes, but as a binary mask. The mask itself becomes a direct-addressable primality database.

To run use 
    python primeOracle.py 1 1000000000

# PrimeOracle

PrimeOracle generates a finite prime/composite field over an integer interval.

Instead of outputting a list of primes, it outputs a binary mask. The mask itself becomes a direct-addressable primality database for the generated range.

In the current implementation, the output is a **DPRH byte-lane mask**:

```text
1 = prime survivor / untouched candidate
0 = composite / cancelled candidate
```

This means PrimeOracle is not just generating primes. It is generating a reusable finite primality field.

---

## Quick Start

Run:

```bash
python primeOracle.py 1 1000000000
```

The first argument is the bottom of the interval.

The second argument is the top of the interval.

So:

```bash
python primeOracle.py 1 1000000000
```

generates a prime/composite field for:

```text
1..1,000,000,000
```

By default, the output file is written as:

```text
primeOracle.bin
```

You can choose an output path:

```bash
python primeOracle.py 1 1000000000 --out /tmp/primeOracle_1b.bin
```

You can also specify worker processes:

```bash
python primeOracle.py 1 1000000000 --workers 8
```

---

## What PrimeOracle Produces

PrimeOracle writes a binary mask file.

The file stores the result of a finite sieve-like cancellation process.

The important shift is this:

```text
Traditional output:
    [2, 3, 5, 7, 11, 13, ...]

PrimeOracle output:
    001101010001010001...
```

The binary field stores primality status.

That makes lookup possible without running a primality test again.

Once a field exists, checking a number inside the generated range becomes a database lookup, not a computation.

---

## Core Idea

For an interval:

```text
[L, R]
```

PrimeOracle chooses a double-power center:

```text
C = 2^(p + 1)
```

where `p` is prime and:

```text
C > R
```

Every number in the interval can then be represented as:

```text
candidate = C - k
```

The interval maps into offset space:

```text
k_min = C - R
k_max = C - L
```

PrimeOracle then works in this offset space.

---

## DPRH

The working name for this approach is:

```text
DPRH = Double-Power Residue Harmonic
```

The current algorithm can be described as:

```text
DPRH Binary Mask Out
```

It uses a wheel of:

```text
M = 30 = 2 × 3 × 5
```

Only offsets are kept where:

```text
gcd(C - k, 30) = 1
```

This removes candidates divisible by `2`, `3`, or `5`.

That leaves 8 residue lanes out of every 30 possible positions.

Each lane has the form:

```text
k = first_k + 30j
```

Each lane starts as a bytearray of `1`s.

Then divisor waves clear composites to `0`.

---

## How Newly Found Primes Become Future Waves

PrimeOracle uses the word “lane” in two related but different ways.

There are:

```text
1. Base wheel lanes
2. Prime divisor-wave lanes
```

The **base wheel lanes** are created first. These come from the `M = 30` wheel:

```text
M = 30 = 2 × 3 × 5
```

The algorithm keeps only offsets where:

```text
gcd(C - k, 30) = 1
```

This creates 8 storage lanes out of every 30 possible residues.

Each base lane has the form:

```text
k = first_k + 30j
```

These are the physical byte-mask lanes written to the output file.

Each position starts alive:

```text
alive[j] = 1
```

At this point, the lane does not yet know whether each surviving position is prime. It only knows that the position is not divisible by `2`, `3`, or `5`.

Then the next primes become waves.

Every prime divisor `d > 5` becomes a new cancellation wave over the existing base lanes.

A divisor wave lands wherever:

```text
C - k ≡ 0 mod d
```

which is equivalent to:

```text
k ≡ C mod d
```

Inside a base lane:

```text
k = first_k + 30j
```

so the wave phase is:

```text
phase_j = ((C mod d - first_k mod d) × inverse_30_mod_d) mod d
```

That prime divisor then clears:

```text
j = phase_j
j = phase_j + d
j = phase_j + 2d
...
```

So every newly discovered prime has two roles:

```text
1. It is a survivor in the prime field.
2. It becomes a future divisor-wave that cancels later composites.
```

This is the recursive structure of the sieve.

A prime is not just an output value. Once discovered, it becomes a new harmonic cancellation channel.

In other words:

```text
survivor prime -> future wave
future wave -> cancels composites
uncancelled points -> new survivor primes
```

This loop is what creates the prime field.

The base lanes stay fixed at the `M = 30` wheel structure, but the divisor-wave set grows as primes are discovered up to the square-root boundary.

So the current implementation can be described as:

```text
Base wheel lanes:
    fixed residue storage lanes from 2 × 3 × 5

Prime divisor waves:
    dynamic cancellation waves generated from each prime d > 5

Final mask:
    the byte field left after every prime divisor wave has landed
```

A compact way to say it:

```text
New primes do not become new storage lanes.
They become new divisor-wave lanes over the existing residue lanes.
```

Or, in the more conceptual DPRH language:

```text
Each newly discovered prime becomes a standalone residue wavelength.
Its wave propagates through the finite offset field and cancels every future coordinate it divides.
The primes that remain are the points no earlier prime wavelength touched.
```


---

## Divisor Waves

A divisor prime `d > 5` cancels a candidate when:

```text
C - k ≡ 0 mod d
```

So:

```text
k ≡ C mod d
```

Inside a lane:

```text
k = first_k + 30j
```

So:

```text
first_k + 30j ≡ C mod d
```

Solving for `j` gives the wave phase:

```text
phase_j = ((C mod d - first_k mod d) × inverse_30_mod_d) mod d
```

The divisor wave clears:

```text
j = phase_j
j = phase_j + d
j = phase_j + 2d
...
```

Each hit becomes:

```text
alive[j] = 0
```

A number is prime if none of the earlier prime divisor waves land on it before the square-root cutoff.

---

## Square-Root Cutoff

A divisor `d` only matters while:

```text
d² <= candidate
```

Since:

```text
candidate = C - k
```

the wave only applies while:

```text
k <= C - d²
```

So every divisor wave has a finite endpoint.

This means every wave is bounded by the generated interval.

PrimeOracle is therefore a finite-field cancellation process.

---

## Interpretation

PrimeOracle treats a finite range as a field of candidate positions.

```text
1 = untouched by divisor waves
0 = touched by at least one divisor wave
```

So:

```text
prime = surviving coordinate
composite = cancelled coordinate
```

A compact way to describe this:

```text
A prime is an untouched point in a finite divisor-wave cancellation field.
```

This is equivalent to sieve-style composite cancellation, but the binary-mask representation is useful because the output itself becomes the database.

---

## Output Format

The current file format starts with:

```text
magic: b"DPRHBIN1"
```

The header stores:

```text
L
R
C
M
lane_count
```

Then each lane stores:

```text
residue
first_k
count
payload
```

The payload is a raw byte mask:

```text
1 byte per DPRH lane position
```

Current output is not yet bit-packed.

That means the current implementation stores:

```text
8/30 bytes per integer in the interval
```

A future bit-packed DPRH lane mask would store:

```text
8/30 bits per integer
```

---

## Why a Mask Instead of a Prime List?

A prime list stores only the primes.

A prime field stores the answer for the whole finite space.

A list says:

```text
Here are the primes.
```

A mask says:

```text
Here is the primality state of every represented position.
```

This makes the mask useful for:

```text
O(1) local primality lookup
range queries
prime-density analysis
prime-gap analysis
binary pattern analysis
memory-mapped APIs
sharded prime/composite databases
```

---

## Full Bitmask vs DPRH Lane Mask

There are two useful database formats:

### Full Bitmask

One bit per integer.

```text
bit = 1 means prime
bit = 0 means non-prime
```

Lookup is extremely simple:

```python
offset = n - L
is_prime = (mask[offset >> 3] >> (offset & 7)) & 1
```

This is the cleanest API-serving format.

### DPRH Lane Bitmask

Stores only positions that survive the `2 × 3 × 5` wheel.

This is smaller:

```text
8/30 bits per integer
```

but lookup requires lane metadata.

The current implementation writes a DPRH byte-lane mask, which is easier to inspect and generate in Python.

---

## Complexity

Let:

```text
W = R - L + 1
```

The current byte-lane output stores approximately:

```text
W × 8/30 bytes
```

So memory and output size scale mostly with interval width.

Divisor wave depth grows with:

```text
sqrt(R)
```

So high windows with the same width can become slower as `R` grows, but the output size is still mostly determined by `W`.

PrimeOracle is still sieve-class behavior. This project is not claiming a new primality theorem.

The interesting part is the finite-field binary representation and the direct-addressable output artifact.

---

## Benchmark Findings

The following results were observed from local Python runs.

### Prefix Run

```text
Range:
    1..100,000,000,000

Count:
    4,118,054,813 primes

Last prime:
    99,999,999,977

Output:
    26,666,666,969 bytes

Time:
    624,978.736 ms
    ~10.42 minutes
```

### High 10B-Wide Window

```text
Range:
    100,000,000,000..110,000,000,000

Count:
    394,050,419 primes

Last prime:
    109,999,999,987

Output:
    2,666,666,972 bytes

Time:
    56,056.260 ms
    ~56.06 seconds
```

### Higher 10B-Wide Window

```text
Range:
    10,000,000,000,000..10,010,000,000,000

Count:
    334,067,230 primes

Last prime:
    10,009,999,999,999

Output:
    2,666,666,972 bytes

Time:
    67,486.061 ms
    ~67.49 seconds
```

### Very High 10B-Wide Window

```text
Range:
    10,000,000,000,000,000..10,000,010,000,000,000

Count:
    271,425,366 primes

Last prime:
    10,000,009,999,999,951

Output:
    2,666,666,972 bytes

Time:
    154,043.249 ms
    ~154.04 seconds
```

These runs suggest that for large finite windows, runtime is mostly width-bound at lower heights, then becomes increasingly divisor-depth-bound as `sqrt(R)` grows.

---

## Findings So Far

PrimeOracle behaves differently depending on the task.

### Single One-Off Primality Test

For one arbitrary high number, Miller-Rabin or similar standard methods are faster.

PrimeOracle is not intended to replace Miller-Rabin for one-off arbitrary sniper tests.

### Massive Range Classification

For classifying every number in a large finite interval, DPRH Binary Mask Out is useful because it applies divisor waves over the whole field instead of running a primality test on each number.

### Repeated Lookup After Generation

Once the binary field exists, lookup becomes extremely fast.

Inside a generated range:

```text
primality test = bit lookup
```

That turns primality into a storage lookup problem.

---

## Possible Uses

PrimeOracle may be useful for:

```text
finite prime/composite databases
local primality APIs
prime-gap analysis
binary mask analysis
range density maps
memory-mapped primality lookup
large sharded prime fields
experiments with prime fields as zero/one sequences
```

A generated mask can also be interpreted as a large binary number:

```text
PrimeFieldInteger(L, R) = Σ 2^(p-L)
```

for every prime `p` in `[L, R]`.

This means every finite range has a deterministic binary signature.

---

## Roadmap Ideas

Possible next steps:

```text
bit-pack the DPRH lane masks
add full-bitmask output mode
add memory-mapped lookup tools
add mask verification tools
add range metadata and checksums
add shard/slice generation
add prime-gap analysis commands
add twin-prime pattern scans using bit operations
implement a Rust or C backend for faster packing and wave application
```

---

## Disclaimer

PrimeOracle is experimental.

It is best understood as a finite-range sieve representation that outputs a reusable prime/composite field.

It does not claim:

```text
a new primality theorem
a replacement for Miller-Rabin for arbitrary one-off values
a proof that it beats all optimized sieves
```

The main claim is narrower:

```text
PrimeOracle generates finite prime/composite fields as binary masks, allowing the output itself to serve as a direct-addressable primality database.
```
