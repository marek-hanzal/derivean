#pragma once

#include "stratified-continuum/schema/FlatChunkedColumnArena.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

// Stack-friendly contiguous small-buffer bucket storing up to InlineCapacity elements inline without
// heap allocation, transparently promoting to contiguous overflow storage only when a column exceeds
// InlineCapacity. Designed for per-column L1-resident staging inside deterministic 256-column chunks.
template <typename ElementType, std::size_t InlineCapacity = 4U> struct InlineColumnBucket {
    std::array<ElementType, InlineCapacity> inlineElements{};
    std::vector<ElementType> overflowElements{};
    std::uint32_t elementCount = 0U;
    bool usingOverflow = false;

    void clear() noexcept {
        elementCount = 0U;
        if (usingOverflow) {
            overflowElements.clear();
            usingOverflow = false;
        }
    }

    [[nodiscard]] bool empty() const noexcept {
        return elementCount == 0U;
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return static_cast<std::size_t>(elementCount);
    }

    [[nodiscard]] ElementType* data() noexcept {
        return usingOverflow ? overflowElements.data() : inlineElements.data();
    }

    [[nodiscard]] const ElementType* data() const noexcept {
        return usingOverflow ? overflowElements.data() : inlineElements.data();
    }

    [[nodiscard]] ElementType* begin() noexcept {
        return data();
    }

    [[nodiscard]] const ElementType* begin() const noexcept {
        return data();
    }

    [[nodiscard]] ElementType* end() noexcept {
        return data() + elementCount;
    }

    [[nodiscard]] const ElementType* end() const noexcept {
        return data() + elementCount;
    }

    [[nodiscard]] ElementType& operator[](std::size_t elementIndex) noexcept {
        return data()[elementIndex];
    }

    [[nodiscard]] const ElementType& operator[](std::size_t elementIndex) const noexcept {
        return data()[elementIndex];
    }

    [[nodiscard]] ElementType& back() noexcept {
        return data()[elementCount - 1U];
    }

    [[nodiscard]] const ElementType& back() const noexcept {
        return data()[elementCount - 1U];
    }

    [[nodiscard]] std::span<ElementType> asSpan() noexcept {
        return std::span<ElementType>(data(), static_cast<std::size_t>(elementCount));
    }

    [[nodiscard]] std::span<const ElementType> asSpan() const noexcept {
        return std::span<const ElementType>(data(), static_cast<std::size_t>(elementCount));
    }

    void reserve(std::size_t requestedCapacity) {
        if (requestedCapacity > InlineCapacity) {
            promoteToOverflow(requestedCapacity);
        }
    }

    void resize(std::size_t newElementCount) {
        if (newElementCount <= InlineCapacity && !usingOverflow) {
            elementCount = static_cast<std::uint32_t>(newElementCount);
            return;
        }
        if (newElementCount > InlineCapacity && !usingOverflow) {
            promoteToOverflow(newElementCount);
        }
        overflowElements.resize(newElementCount);
        elementCount = static_cast<std::uint32_t>(newElementCount);
    }

    void push_back(const ElementType& value) {
        if (!usingOverflow && elementCount < InlineCapacity) {
            inlineElements[elementCount++] = value;
            return;
        }
        if (!usingOverflow) {
            promoteToOverflow(InlineCapacity * 2U);
        }
        overflowElements.push_back(value);
        elementCount = static_cast<std::uint32_t>(overflowElements.size());
    }

    void push_back(ElementType&& value) {
        if (!usingOverflow && elementCount < InlineCapacity) {
            inlineElements[elementCount++] = std::move(value);
            return;
        }
        if (!usingOverflow) {
            promoteToOverflow(InlineCapacity * 2U);
        }
        overflowElements.push_back(std::move(value));
        elementCount = static_cast<std::uint32_t>(overflowElements.size());
    }

    void pop_back() noexcept {
        if (elementCount == 0U) {
            return;
        }
        --elementCount;
        if (usingOverflow) {
            overflowElements.pop_back();
        }
    }

    void insertAt(std::size_t insertionIndex, const ElementType& value) {
        const std::size_t clampedIndex = std::min(insertionIndex, static_cast<std::size_t>(elementCount));
        if (!usingOverflow && elementCount < InlineCapacity) {
            for (std::size_t moveIndex = elementCount; moveIndex > clampedIndex; --moveIndex) {
                inlineElements[moveIndex] = std::move(inlineElements[moveIndex - 1U]);
            }
            inlineElements[clampedIndex] = value;
            ++elementCount;
            return;
        }
        if (!usingOverflow) {
            promoteToOverflow(InlineCapacity * 2U);
        }
        overflowElements.insert(overflowElements.begin() + static_cast<std::ptrdiff_t>(clampedIndex), value);
        elementCount = static_cast<std::uint32_t>(overflowElements.size());
    }

    ElementType* insert(const ElementType* position, const ElementType& value) {
        const auto insertionIndex = static_cast<std::size_t>(position - data());
        insertAt(insertionIndex, value);
        return data() + insertionIndex;
    }

    template <typename InputIterator> void assignRange(InputIterator firstElement, InputIterator lastElement) {
        clear();
        const auto count = static_cast<std::size_t>(std::distance(firstElement, lastElement));
        if (count <= InlineCapacity) {
            std::copy(firstElement, lastElement, inlineElements.begin());
            elementCount = static_cast<std::uint32_t>(count);
            return;
        }
        overflowElements.assign(firstElement, lastElement);
        usingOverflow = true;
        elementCount = static_cast<std::uint32_t>(overflowElements.size());
    }

    template <typename InputIterator> void appendRange(InputIterator firstElement, InputIterator lastElement) {
        const auto count = static_cast<std::size_t>(std::distance(firstElement, lastElement));
        if (count == 0U) {
            return;
        }
        const std::size_t finalCount = static_cast<std::size_t>(elementCount) + count;
        if (!usingOverflow && finalCount <= InlineCapacity) {
            std::copy(firstElement, lastElement, inlineElements.begin() + static_cast<std::ptrdiff_t>(elementCount));
            elementCount = static_cast<std::uint32_t>(finalCount);
            return;
        }
        if (!usingOverflow) {
            promoteToOverflow(finalCount);
        }
        overflowElements.insert(overflowElements.end(), firstElement, lastElement);
        elementCount = static_cast<std::uint32_t>(overflowElements.size());
    }

  private:
    void promoteToOverflow(std::size_t targetCapacity) {
        overflowElements.clear();
        overflowElements.reserve(std::max(targetCapacity, static_cast<std::size_t>(elementCount) + 1U));
        for (std::uint32_t slotIndex = 0U; slotIndex < elementCount; ++slotIndex) {
            overflowElements.push_back(std::move(inlineElements[slotIndex]));
        }
        usingOverflow = true;
    }
};

} // namespace derivean::engine::stratifiedContinuum
