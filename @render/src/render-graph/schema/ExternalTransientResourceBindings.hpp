#pragma once

#include "render-graph/constant/RenderGraphConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::renderGraph {

// Imported external GPU handles bound to transient resource descriptors marked importedExternal = true.
struct ExternalTransientTextureBinding {
    std::uint32_t resourceIdentifier = invalidTransientResourceIdentifier;
    SDL_GPUTexture* textureHandle = nullptr;
};

struct ExternalTransientBufferBinding {
    std::uint32_t resourceIdentifier = invalidTransientResourceIdentifier;
    SDL_GPUBuffer* bufferHandle = nullptr;
};

inline constexpr std::size_t externalTransientBindingInlineCapacity = 16U;

// Inline-buffered list avoiding per-frame heap allocations for small external transient binding tables while
// spilling transparently to heap storage if a graph exceeds inline capacity.
template <typename BindingType, std::size_t inlineCapacity = externalTransientBindingInlineCapacity>
struct InlineExternalTransientBindingList {
    std::array<BindingType, inlineCapacity> inlineEntries{};
    std::size_t inlineCount = 0U;
    std::vector<BindingType> overflowEntries{};

    void push_back(const BindingType& binding) {
        if (overflowEntries.empty() && inlineCount < inlineCapacity) {
            inlineEntries[inlineCount++] = binding;
            return;
        }
        if (overflowEntries.empty()) {
            overflowEntries.reserve(inlineCapacity * 2U);
            for (std::size_t index = 0U; index < inlineCount; ++index) {
                overflowEntries.push_back(inlineEntries[index]);
            }
            inlineCount = 0U;
        }
        overflowEntries.push_back(binding);
    }

    void clear() noexcept {
        inlineCount = 0U;
        overflowEntries.clear();
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return overflowEntries.empty() ? inlineCount : overflowEntries.size();
    }

    [[nodiscard]] bool empty() const noexcept {
        return size() == 0U;
    }

    [[nodiscard]] const BindingType* data() const noexcept {
        return overflowEntries.empty() ? inlineEntries.data() : overflowEntries.data();
    }

    [[nodiscard]] BindingType* data() noexcept {
        return overflowEntries.empty() ? inlineEntries.data() : overflowEntries.data();
    }

    [[nodiscard]] const BindingType* begin() const noexcept {
        return data();
    }

    [[nodiscard]] const BindingType* end() const noexcept {
        return data() + size();
    }

    [[nodiscard]] BindingType* begin() noexcept {
        return data();
    }

    [[nodiscard]] BindingType* end() noexcept {
        return data() + size();
    }

    [[nodiscard]] const BindingType& operator[](std::size_t index) const noexcept {
        return data()[index];
    }

    [[nodiscard]] BindingType& operator[](std::size_t index) noexcept {
        return data()[index];
    }
};

struct ExternalTransientResourceBindings {
    InlineExternalTransientBindingList<ExternalTransientTextureBinding> textures{};
    InlineExternalTransientBindingList<ExternalTransientBufferBinding> buffers{};
};

} // namespace derivean::render::renderGraph
