// ring_buffer.h: a thread-safe ring buffer that delivers overlapping frames of a sample stream

/*
% Revision History:
%   2023: First release
%   2026-12-24: Block length, overlap and rate ratio specified independently: a read returns
%       outBlockSize + outputOverlap samples and advances by outBlockSize * inRate / outRate
%       samples (exact rational hop; outBlockSize at equal rates, so the overlap is kept);
%       arguments validated; no console output; available() and readPosition() added.
%   2026 (v5.1.0): Capacity rule added to the constructor (a capacity that holds one block and
%       one frame could still stall for ever: neither a write nor a read possible).
%
% Reza Sameni, 2023-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/

#ifndef RINGBUFFER_H
#define RINGBUFFER_H

#include <cstddef>
#include <cstdint>
#include <mutex>
#include <vector>

// Semantics (all lengths are counts of stored samples):
//   - write(data) appends exactly inBlockSize samples; it is rejected (returns false, buffer
//     unchanged) if data.size() != inBlockSize or if fewer than inBlockSize slots are free.
//   - read(frame) returns the frame of L = outBlockSize + outputOverlap consecutive samples
//     starting at the read position s_k (k = 0, 1, ... successful reads), then advances the
//     read position to s_{k+1} = floor((k + 1) * outBlockSize * inRate / outRate).
//     The hop h_k = s_{k+1} - s_k is outBlockSize at equal rates (the outputOverlap last
//     samples of a frame are the first ones of the next); for unequal rates it is the
//     fractional hop outBlockSize * inRate / outRate, realized exactly by integer
//     accumulation (the hops take the floor or the ceiling of that ratio and never drift).
//     A read succeeds only if max(L, h_k) samples are available from s_k; otherwise it
//     returns false, clears frame and changes nothing.
//   - Samples before the read position are freed; available() counts the samples from the
//     read position to the write position.
// inRate and outRate are the sampling rates (any common unit) of the producer and of the
// consumer's clock: each read stands for outBlockSize samples at outRate.
class RingBuffer {
public:
    // Throws std::invalid_argument unless capacity, rates and block sizes are positive,
    // inBlockSize <= capacity, outBlockSize + outputOverlap <= capacity, the largest hop
    // H = ceil(outBlockSize * inRate / outRate) <= capacity, and the capacity is large enough
    // for writes and reads to alternate without a permanent stall:
    //     g * (floor((capacity - inBlockSize) / g) + 1) >= max(outBlockSize + outputOverlap, H),
    // with g = gcd(inBlockSize, hop) when the hop outBlockSize * inRate / outRate is an integer
    // and g = 1 otherwise. For g = 1 this is
    //     capacity >= inBlockSize - 1 + max(outBlockSize + outputOverlap, H).
    // (The stored count is always a multiple of g; the rule guarantees that whenever a write
    // is refused, a read is possible. It is sufficient: a few fractional-hop configurations
    // that never stall are rejected too.)
    RingBuffer(size_t capacity, size_t inRate, size_t outRate, size_t inBlockSize,
               size_t outBlockSize, size_t outputOverlap);
    bool write(const std::vector<float>& data);
    bool read(std::vector<float>& data);
    size_t available() const;            // samples stored from the read position on
    std::uint64_t readPosition() const;  // s_k: index of the next frame's first sample in the stream

private:
    std::vector<float> buffer;
    size_t capacity;
    std::uint64_t inRate;
    std::uint64_t outRate;
    size_t inBlockSize;
    size_t outBlockSize;
    size_t outputOverlap;
    std::uint64_t written;     // samples written since construction
    std::uint64_t readPos;     // s_k
    std::uint64_t hopNum;      // outBlockSize * inRate
    std::uint64_t remainder;   // (k * hopNum) mod outRate
    mutable std::mutex mutex;
};

#endif // RINGBUFFER_H
