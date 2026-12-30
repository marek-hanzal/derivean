#pragma once

#include <RmlUi/Core/FileInterface.h>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <unordered_map>
#include <vector>

namespace derivean::application::catalog {

// Serves catalog RML/RCSS documents from @app/test/catalog/ui/ while delegating embedded fonts to derivean-app-core.
class CatalogFileBackend final : public Rml::FileInterface {
  public:
    explicit CatalogFileBackend(std::filesystem::path interfaceDirectory)
        : interfaceDirectory_(std::move(interfaceDirectory)) {
    }

    Rml::FileHandle Open(const Rml::String& resourcePath) override;
    void Close(Rml::FileHandle fileHandle) override;
    std::size_t Read(void* destinationBuffer, std::size_t requestedBytes, Rml::FileHandle fileHandle) override;
    bool Seek(Rml::FileHandle fileHandle, long offsetBytes, int originMode) override;
    std::size_t Tell(Rml::FileHandle fileHandle) override;
    std::size_t Length(Rml::FileHandle fileHandle) override;

  private:
    struct OpenStream {
        std::vector<std::uint8_t> ownedBytes{};
        const std::uint8_t* dataPointer = nullptr;
        std::size_t byteCount = 0U;
        std::size_t readOffset = 0U;
    };

    std::filesystem::path interfaceDirectory_{};
    Rml::FileHandle nextHandleValue_ = 1U;
    std::unordered_map<Rml::FileHandle, OpenStream> openStreams_{};
};

} // namespace derivean::application::catalog
