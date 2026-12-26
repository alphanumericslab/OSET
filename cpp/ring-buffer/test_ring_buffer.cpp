// test_ring_buffer.cpp: tests of the RingBuffer class (read starts, frame contents and number of
// successful reads; see ring_buffer.h for the semantics)

/*
% Revision History:
%   2023: First release
%   2026-12-24: Rewritten as assertions on read starts, contents and counts: the review example,
%       overlap, zero overlap, wraparound, exhaustion, rejected writes, fractional hops and
%       invalid arguments.
%   2026 (v5.1.0): Capacity rule: the configuration that stalled for ever (capacity 5, blocks of
%       4 in, frame 4, hop 3) is rejected, aligned configurations are accepted, and every accepted
%       small configuration runs 400 writes/reads under three policies without a stall.
%
% Reza Sameni, 2023-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/

#include "ring_buffer.h"
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAIL: " << what << std::endl;
        ++failures;
    }
}

// Samples start, start + 1, ... (the stream value equals its index, so contents identify starts)
static std::vector<float> ramp(std::uint64_t start, size_t n) {
    std::vector<float> v(n);
    for (size_t i = 0; i < n; ++i) v[i] = static_cast<float>(start + i);
    return v;
}

// Reads until a read fails; checks every frame against the expected starts (ramp stream).
static void readAll(RingBuffer& r, size_t frame, const std::vector<std::uint64_t>& starts,
                    const std::string& name) {
    std::vector<float> data;
    size_t k = 0;
    while (true) {
        std::uint64_t s = r.readPosition();
        size_t before = r.available();
        if (!r.read(data)) {
            check(data.empty(), name + ": a failed read returns an empty frame");
            check(r.readPosition() == s && r.available() == before,
                  name + ": a failed read changes nothing");
            break;
        }
        check(k < starts.size(), name + ": more successful reads than expected");
        if (k >= starts.size()) break;
        check(s == starts[k], name + ": read " + std::to_string(k) + " starts at " +
                                  std::to_string(s) + ", expected " + std::to_string(starts[k]));
        check(data == ramp(starts[k], frame), name + ": contents of read " + std::to_string(k));
        ++k;
    }
    check(k == starts.size(), name + ": " + std::to_string(k) + " successful reads, expected " +
                                  std::to_string(starts.size()));
}

int main() {
    // The review example: block 4, no overlap, equal rates, two writes of 4: starts 0 and 4,
    // then insufficient data.
    {
        RingBuffer r(8, 1, 1, 4, 4, 0);
        check(r.write(ramp(0, 4)) && r.write(ramp(4, 4)), "review example: writes");
        readAll(r, 4, {0, 4}, "review example");
        check(r.available() == 0, "review example: everything consumed");
    }

    // Overlap at equal rates: a read consumes the block (10) and keeps the overlap (2).
    {
        RingBuffer r(100, 1, 1, 10, 10, 2);
        for (std::uint64_t b = 0; b < 5; ++b) check(r.write(ramp(10 * b, 10)), "overlap: write");
        readAll(r, 12, {0, 10, 20, 30}, "overlap");  // the frame at 40 needs 12 > 10 samples
        check(r.available() == 10, "overlap: the last block stays");
    }

    // Wraparound with overlap, interleaved writes and reads through a small buffer: frame k
    // starts at 3k for every k, over many turns of the buffer.
    {
        RingBuffer r(8, 1, 1, 3, 3, 1);
        std::uint64_t next = 0, k = 0;
        std::vector<float> data;
        while (next < 300) {
            while (r.write(ramp(next, 3))) next += 3;
            check(!r.write(ramp(next, 3)), "wraparound: a write to a full buffer is rejected");
            while (r.read(data)) {
                check(data == ramp(3 * k, 4), "wraparound: contents of read " + std::to_string(k));
                ++k;
            }
        }
        check(k == (next - 1) / 3, "wraparound: number of reads");  // frames of 4 inside [0, next)
    }

    // Zero overlap across the wrap point (capacity not a multiple of the blocks).
    {
        RingBuffer r(5, 1, 1, 2, 3, 0);
        std::uint64_t next = 0, k = 0;
        std::vector<float> data;
        for (int turn = 0; turn < 50; ++turn) {
            while (r.write(ramp(next, 2))) next += 2;
            while (r.read(data)) {
                check(data == ramp(3 * k, 3), "zero overlap: contents of read " + std::to_string(k));
                ++k;
            }
        }
        check(k == next / 3, "zero overlap: number of reads");
    }

    // Exhaustion, then resumption after more data.
    {
        RingBuffer r(16, 1, 1, 4, 3, 1);
        check(r.write(ramp(0, 4)) && r.write(ramp(4, 4)), "exhaustion: writes");
        readAll(r, 4, {0, 3}, "exhaustion");  // the frame at 6 needs 4 > 2 samples
        check(r.write(ramp(8, 4)), "exhaustion: write after exhaustion");
        readAll(r, 4, {6}, "exhaustion, resumed");  // 9 needs 4 > 3 samples
    }

    // Rejected writes (overflow, wrong block size) leave the stored data intact.
    {
        RingBuffer r(10, 1, 1, 6, 4, 0);
        check(r.write(ramp(0, 6)), "rejected write: first write");
        check(!r.write(ramp(100, 6)), "rejected write: overflow is rejected");
        check(!r.write(ramp(100, 5)), "rejected write: wrong block size is rejected");
        check(r.available() == 6, "rejected write: nothing stored by rejected writes");
        readAll(r, 4, {0}, "rejected write");
        check(r.write(ramp(6, 6)), "rejected write: write after the read");
        readAll(r, 4, {4, 8}, "rejected write, continued");
    }

    // Fractional hop 4/3 (inRate 1, outRate 3, block 4): s_k = floor(4k/3).
    {
        RingBuffer r(64, 1, 3, 4, 4, 0);
        for (std::uint64_t b = 0; b < 4; ++b) check(r.write(ramp(4 * b, 4)), "hop 4/3: write");
        readAll(r, 4, {0, 1, 2, 4, 5, 6, 8, 9, 10, 12}, "hop 4/3");
    }

    // Fractional hop 10/3 (inRate 2, outRate 3, block 5).
    {
        RingBuffer r(64, 2, 3, 5, 5, 0);
        for (std::uint64_t b = 0; b < 5; ++b) check(r.write(ramp(5 * b, 5)), "hop 10/3: write");
        readAll(r, 5, {0, 3, 6, 10, 13, 16, 20}, "hop 10/3");  // 23 needs 5 > 2 samples
    }

    // Hop larger than the frame (inRate 3, outRate 1, block 2, overlap 1: hop 6, frame 3): the
    // samples between frames are skipped, and a read needs the whole hop.
    {
        RingBuffer r(32, 3, 1, 4, 2, 1);
        for (std::uint64_t b = 0; b < 6; ++b) check(r.write(ramp(4 * b, 4)), "hop 6: write");
        readAll(r, 3, {0, 6, 12, 18}, "hop 6");
        check(r.write(ramp(24, 4)), "hop 6: write");
        readAll(r, 3, {}, "hop 6, 4 samples < hop");
        check(r.write(ramp(28, 4)), "hop 6: write");
        readAll(r, 3, {24}, "hop 6, resumed");
    }

    // Invalid arguments are rejected.
    {
        auto rejects = [](size_t c, size_t ir, size_t orate, size_t ib, size_t ob, size_t ov) {
            try {
                RingBuffer r(c, ir, orate, ib, ob, ov);
            } catch (const std::invalid_argument&) {
                return true;
            }
            return false;
        };
        check(rejects(0, 1, 1, 1, 1, 0), "capacity 0 is rejected");
        check(rejects(8, 0, 1, 4, 4, 0), "inRate 0 is rejected");
        check(rejects(8, 1, 0, 4, 4, 0), "outRate 0 is rejected");
        check(rejects(8, 1, 1, 0, 4, 0), "inBlockSize 0 is rejected");
        check(rejects(8, 1, 1, 4, 0, 0), "outBlockSize 0 is rejected");
        check(rejects(8, 1, 1, 9, 4, 0), "inBlockSize > capacity is rejected");
        check(rejects(8, 1, 1, 4, 6, 3), "frame > capacity is rejected");
        check(rejects(8, 3, 1, 4, 3, 0), "hop > capacity is rejected");
        check(!rejects(8, 1, 1, 4, 4, 4), "frame == capacity is accepted");

        // Capacity rule (no permanent stall). Formerly accepted: after two write/read pairs
        // 2 samples were stored and 3 slots free, so neither a write (4) nor a read (4) could
        // ever succeed again.
        check(rejects(5, 1, 1, 4, 3, 1), "capacity 5, blocks 4, frame 4, hop 3 (stalls) is rejected");
        check(!rejects(7, 1, 1, 4, 3, 1), "the same blocks with capacity 7 = 4 - 1 + 4 are accepted");
        check(rejects(6, 1, 1, 4, 3, 1), "the same blocks with capacity 6 are rejected");
        check(!rejects(4, 1, 1, 4, 4, 0), "aligned equal blocks, capacity of one block, are accepted");
        check(!rejects(8, 1, 1, 4, 4, 2), "aligned blocks with overlap (stored counts 0, 4, 8) are accepted");
        check(!rejects(6, 1, 1, 2, 4, 0), "blocks of 2 in, 4 out (stored counts even) are accepted");
        check(rejects(8, 2, 3, 5, 5, 0), "fractional hop 10/3, capacity 8 < 5 - 1 + 5 is rejected");
        check(!rejects(9, 2, 3, 5, 5, 0), "fractional hop 10/3, capacity 9 = 5 - 1 + 5 is accepted");

        // Every accepted small configuration keeps running: at each step one of write/read
        // succeeds, whichever is tried first (policy 0: write first, 1: read first, 2: mixed).
        long accepted = 0, stalls = 0;
        for (size_t c = 1; c <= 12; ++c)
            for (size_t ir = 1; ir <= 3; ++ir)
                for (size_t orate = 1; orate <= 3; ++orate)
                    for (size_t ib = 1; ib <= 6; ++ib)
                        for (size_t ob = 1; ob <= 6; ++ob)
                            for (size_t ov = 0; ov <= 2; ++ov) {
                                if (rejects(c, ir, orate, ib, ob, ov)) continue;
                                ++accepted;
                                for (int policy = 0; policy < 3; ++policy) {
                                    RingBuffer r(c, ir, orate, ib, ob, ov);
                                    const std::vector<float> block(ib, 1.0f);
                                    std::vector<float> frame;
                                    std::uint32_t lcg = 12345u;
                                    for (int step = 0; step < 400; ++step) {
                                        lcg = lcg * 1664525u + 1013904223u;
                                        const bool writeFirst =
                                            policy == 0 || (policy == 2 && (lcg >> 16) % 2 == 0);
                                        const bool ok = writeFirst ? (r.write(block) || r.read(frame))
                                                                   : (r.read(frame) || r.write(block));
                                        if (!ok) {
                                            ++stalls;
                                            break;
                                        }
                                    }
                                }
                            }
        check(accepted > 1000, "the stall test ran on accepted configurations");
        check(stalls == 0, std::to_string(stalls) + " accepted configuration/policy pairs stalled");
    }

    if (failures) {
        std::cerr << failures << " ring buffer check(s) failed." << std::endl;
        return 1;
    }
    std::cout << "PASS" << std::endl;
    return 0;
}
