// ring_buffer.cpp: implementation of the RingBuffer class (see ring_buffer.h for the semantics)

/*
% Revision History:
%   2023: First release
%   2026-12-24: A read consumed only the overlap at equal rates (it rewound by the rate-scaled
%       block length after reading block + overlap samples); the read position now advances
%       by the exact hop outBlockSize * inRate / outRate (see ring_buffer.h).
%
% Reza Sameni, 2023-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/

#include "ring_buffer.h"
#include <algorithm>
#include <stdexcept>

RingBuffer::RingBuffer(size_t capacity, size_t inRate, size_t outRate, size_t inBlockSize,
                       size_t outBlockSize, size_t outputOverlap)
    : capacity(capacity), inRate(inRate), outRate(outRate), inBlockSize(inBlockSize),
      outBlockSize(outBlockSize), outputOverlap(outputOverlap), written(0), readPos(0),
      hopNum(0), remainder(0) {
    if (capacity == 0 || inRate == 0 || outRate == 0 || inBlockSize == 0 || outBlockSize == 0) {
        throw std::invalid_argument("RingBuffer: capacity, rates and block sizes must be positive.");
    }
    if (inBlockSize > capacity || outBlockSize + outputOverlap > capacity) {
        throw std::invalid_argument(
            "RingBuffer: a block (or a frame, outBlockSize + outputOverlap) exceeds the capacity.");
    }
    hopNum = static_cast<std::uint64_t>(outBlockSize) * this->inRate;
    if ((hopNum + this->outRate - 1) / this->outRate > capacity) {
        throw std::invalid_argument(
            "RingBuffer: the hop outBlockSize * inRate / outRate exceeds the capacity.");
    }
    buffer.resize(capacity, 0.0f);
}

bool RingBuffer::write(const std::vector<float>& data) {
    std::lock_guard<std::mutex> lock(mutex);
    if (data.size() != inBlockSize) {
        return false;  // block size mismatch
    }
    if (inBlockSize > capacity - static_cast<size_t>(written - readPos)) {
        return false;  // overflow: not enough free slots
    }
    for (size_t i = 0; i < inBlockSize; ++i) {
        buffer[(written + i) % capacity] = data[i];
    }
    written += inBlockSize;
    return true;
}

bool RingBuffer::read(std::vector<float>& data) {
    std::lock_guard<std::mutex> lock(mutex);
    data.clear();
    const std::uint64_t frame = outBlockSize + outputOverlap;
    // hop of this read: s_{k+1} - s_k, with s_k = floor(k * hopNum / outRate)
    const std::uint64_t step = remainder + hopNum;
    const std::uint64_t hop = step / outRate;
    if (written - readPos < std::max(frame, hop)) {
        return false;  // insufficient data
    }
    data.resize(frame);
    for (std::uint64_t i = 0; i < frame; ++i) {
        data[i] = buffer[(readPos + i) % capacity];
    }
    readPos += hop;
    remainder = step % outRate;
    return true;
}

size_t RingBuffer::available() const {
    std::lock_guard<std::mutex> lock(mutex);
    return static_cast<size_t>(written - readPos);
}

std::uint64_t RingBuffer::readPosition() const {
    std::lock_guard<std::mutex> lock(mutex);
    return readPos;
}
