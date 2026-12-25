# Ring Buffer

`RingBuffer` (`ring_buffer.h`, `ring_buffer.cpp`) is a thread-safe C++ ring buffer of `float` samples
that a producer fills with fixed-size blocks and a consumer reads as overlapping frames, possibly on a
different clock. It is standalone C++17 code (no MATLAB or Python counterpart).

## Parameters

```cpp
RingBuffer(size_t capacity, size_t inRate, size_t outRate,
           size_t inBlockSize, size_t outBlockSize, size_t outputOverlap);
```

All lengths are counts of stored samples.

| Parameter | Meaning |
|---|---|
| `capacity` | number of samples the buffer holds |
| `inRate`, `outRate` | sampling rates (any common unit, e.g. Hz) of the producer and of the consumer's clock |
| `inBlockSize` | samples per `write` |
| `outBlockSize` | block length of a read: the read position advances by `outBlockSize * inRate / outRate` samples |
| `outputOverlap` | extra samples returned after the block (re-read by the next frame at equal rates) |

The constructor throws `std::invalid_argument` unless the capacity, rates and block sizes are positive,
`inBlockSize <= capacity`, `outBlockSize + outputOverlap <= capacity` and the largest hop
`ceil(outBlockSize * inRate / outRate) <= capacity`.

## Semantics

- `write(data)` appends exactly `inBlockSize` samples. It returns `false` and leaves the buffer
  unchanged if `data.size() != inBlockSize` or fewer than `inBlockSize` slots are free.
- `read(frame)` returns the `outBlockSize + outputOverlap` consecutive samples starting at the read
  position `s_k` (`k` = number of successful reads so far), then moves the read position to
  `s_{k+1} = floor((k + 1) * outBlockSize * inRate / outRate)`.
  - At equal rates the hop is `outBlockSize`: a read consumes the block and keeps the overlap, which is
    the start of the next frame.
  - For unequal rates the hop is the fractional `outBlockSize * inRate / outRate`, realized exactly by
    integer accumulation: each hop is the floor or the ceiling of that ratio, and the read positions
    never drift (e.g. block 4, `inRate` 1, `outRate` 3: starts 0, 1, 2, 4, 5, 6, 8, ...). A hop longer
    than the frame skips the samples between frames.
  - A read succeeds only if `max(frame length, hop)` samples are stored from `s_k`; otherwise it returns
    `false`, clears `frame` and changes nothing.
- Samples before the read position are freed for writing. `available()` returns the number of samples
  stored from the read position on, `readPosition()` the stream index `s_k` of the next frame.
- `write`, `read`, `available` and `readPosition` lock a mutex; nothing is printed.

Example (the case of the 2026 pre-release review): `RingBuffer r(8, 1, 1, 4, 4, 0)`, writes of
`[0, 1, 2, 3]` and `[4, 5, 6, 7]`: the reads return `[0, 1, 2, 3]`, `[4, 5, 6, 7]`, then `false`.

## Test

`test_ring_buffer.cpp` asserts the read starts, the frame contents and the number of successful reads
for the example above, overlap, zero overlap, wraparound through a small buffer, exhaustion and
resumption, rejected writes (overflow, wrong block size) that keep the stored data, fractional hops
(4/3 and 10/3), a hop longer than the frame, and invalid constructor arguments:

```bash
c++ -std=c++17 -Wall test_ring_buffer.cpp ring_buffer.cpp -o test_ring_buffer && ./test_ring_buffer
```

`cpp/run_tests.sh` runs it with the other C++ tests.

## Revision history

- 2023: First release
- 2026-12-24: A read consumed only the overlap at equal rates (it rewound by the rate-scaled block
  after reading block + overlap samples); block length, overlap and rate ratio are now specified
  independently (semantics above), the arguments are validated and the tests assert starts, contents
  and counts.

## Credit information

Reza Sameni, 2023-2026 The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
