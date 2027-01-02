#pragma once

#include "resource/fn/EmbeddedResources.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"
#include "slot-map/schema/SlotMap.hpp"

#include <RmlUi/Core/FileInterface.h>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace derivean::render::interfaceBackend {

// Rml::FileInterface reading from a primary embedded resource table with fallback to render resources (fonts).
class EmbeddedInterfaceFileBackend final : public Rml::FileInterface {
  public:
    using ResourceLookupFunction = terrain::EmbeddedResourceView (*)(std::string_view) noexcept;

    explicit EmbeddedInterfaceFileBackend(ResourceLookupFunction primaryLookup = findEmbeddedRenderResource,
                                          ResourceLookupFunction fallbackLookup = findEmbeddedRenderResource) noexcept
        : primaryLookup_(primaryLookup), fallbackLookup_(fallbackLookup) {
    }

    Rml::FileHandle Open(const Rml::String& resourcePath) override;
    void Close(Rml::FileHandle fileHandle) override;
    std::size_t Read(void* destinationBuffer, std::size_t requestedBytes, Rml::FileHandle fileHandle) override;
    bool Seek(Rml::FileHandle fileHandle, long offsetBytes, int originMode) override;
    std::size_t Tell(Rml::FileHandle fileHandle) override;
    std::size_t Length(Rml::FileHandle fileHandle) override;

  private:
    struct EmbeddedInterfaceStreamTag {};

    using EmbeddedInterfaceStreamHandle = engine::slotMap::SlotHandle<EmbeddedInterfaceStreamTag>;

    static_assert(sizeof(Rml::FileHandle) == sizeof(std::uint64_t));

    struct OpenEmbeddedStream {
        const std::uint8_t* dataPointer = nullptr;
        std::size_t byteCount = 0;
        std::size_t readOffset = 0;
    };

    ResourceLookupFunction primaryLookup_ = nullptr;
    ResourceLookupFunction fallbackLookup_ = nullptr;
    engine::slotMap::SlotMap<OpenEmbeddedStream, EmbeddedInterfaceStreamTag> openStreams_{};
};

} // namespace derivean::render::interfaceBackend
