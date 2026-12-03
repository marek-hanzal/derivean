#pragma once

#include "tectonics/type/SlabPathParcel.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::tectonics {

// Small-buffer head-indexed queue replacing std::deque and avoiding heap allocations
// for typical 1-parcel shallow trenches while keeping SlabPathContact compact (192 B).
struct SlabParcelQueue {
    static constexpr size_t InlineCap = 1;
    static_assert(InlineCap == 1, "move constructor/assignment copy only inlineBuf[0]");
    std::array<SlabPathParcel, InlineCap> inlineBuf{};
    std::vector<SlabPathParcel> heap;
    uint32_t head{};
    uint8_t inlineSize{};
    bool useHeap{};

    SlabParcelQueue() = default;
    SlabParcelQueue(const SlabParcelQueue&) = default;
    SlabParcelQueue& operator=(const SlabParcelQueue&) = default;
    SlabParcelQueue(SlabParcelQueue&& other) noexcept
        : heap(std::move(other.heap)),
          head(other.head), inlineSize(other.inlineSize), useHeap(other.useHeap) {
        if (!useHeap && inlineSize > head) inlineBuf[0] = other.inlineBuf[0];
        other.head = 0;
        other.inlineSize = 0;
        other.useHeap = false;
    }
    SlabParcelQueue& operator=(SlabParcelQueue&& other) noexcept {
        if (this != &other) {
            heap = std::move(other.heap);
            other.heap.clear();
            head = other.head;
            inlineSize = other.inlineSize;
            useHeap = other.useHeap;
            if (!useHeap && inlineSize > head) inlineBuf[0] = other.inlineBuf[0];
            other.head = 0;
            other.inlineSize = 0;
            other.useHeap = false;
        }
        return *this;
    }

    SlabPathParcel* data() { return useHeap ? heap.data() : inlineBuf.data(); }
    const SlabPathParcel* data() const { return useHeap ? heap.data() : inlineBuf.data(); }
    size_t totalCount() const { return useHeap ? heap.size() : size_t(inlineSize); }

    bool empty() const { return size_t(head) >= totalCount(); }
    size_t size() const { return totalCount() - size_t(head); }
    SlabPathParcel& front() { return data()[head]; }
    const SlabPathParcel& front() const { return data()[head]; }
    SlabPathParcel& back() { return data()[totalCount() - 1]; }
    const SlabPathParcel& back() const { return data()[totalCount() - 1]; }
    SlabPathParcel* begin() { return data() + head; }
    SlabPathParcel* end() { return data() + totalCount(); }
    const SlabPathParcel* begin() const { return data() + head; }
    const SlabPathParcel* end() const { return data() + totalCount(); }
    void reserve(size_t count) {
        if (count > InlineCap && !useHeap) {
            heap.reserve(count);
            for (size_t i = head; i < inlineSize; ++i) heap.push_back(inlineBuf[i]);
            head = 0;
            inlineSize = 0;
            useHeap = true;
        } else if (useHeap) {
            heap.reserve(size_t(head) + count);
        }
    }
    void push_back(const SlabPathParcel& p) {
        if (!useHeap) {
            if (inlineSize == InlineCap && head > 0) {
                const uint8_t count = uint8_t(inlineSize - head);
                for (uint8_t i = 0; i < count; ++i) inlineBuf[i] = inlineBuf[head + i];
                inlineSize = count;
                head = 0;
            }
            if (inlineSize < InlineCap) {
                inlineBuf[inlineSize++] = p;
                return;
            }
            heap.reserve(4);
            for (size_t i = head; i < inlineSize; ++i) heap.push_back(inlineBuf[i]);
            head = 0;
            inlineSize = 0;
            useHeap = true;
        }
        heap.push_back(p);
    }
    void pop_front() {
        ++head;
        if (!useHeap) {
            if (head >= inlineSize) {
                inlineSize = 0;
                head = 0;
            }
        } else if (size_t(head) >= heap.size()) {
            heap.clear();
            head = 0;
        } else if (head >= 8 && size_t(head) * 2 >= heap.size()) {
            heap.erase(heap.begin(), heap.begin() + ptrdiff_t(head));
            head = 0;
        }
    }
    void pop_back() {
        if (!useHeap) {
            --inlineSize;
            if (head >= inlineSize) {
                inlineSize = 0;
                head = 0;
            }
        } else {
            heap.pop_back();
            if (size_t(head) >= heap.size()) {
                heap.clear();
                head = 0;
            }
        }
    }
    void clear() {
        heap.clear();
        head = 0;
        inlineSize = 0;
        useHeap = false;
    }
    bool operator==(const SlabParcelQueue& other) const {
        return size() == other.size() && std::equal(begin(), end(), other.begin());
    }
};

} // namespace derivean::tectonics
