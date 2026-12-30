#pragma once

#include "ui/service/InterfaceFileBackend.hpp"

#include <RmlUi/Core/FileInterface.h>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <unordered_map>

namespace derivean::application::catalog {

// Serves catalog RML/RCSS files from @app/test/catalog/ui/ and delegates embedded fonts to ui::InterfaceFileBackend.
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
    struct DiskFileHandleRecord {
        std::unique_ptr<std::ifstream> inputStream{};
        std::size_t totalByteCount = 0U;
    };

    static constexpr Rml::FileHandle diskHandleBit = Rml::FileHandle{1U} << 63U;

    [[nodiscard]] static bool isDiskHandle(Rml::FileHandle fileHandle) noexcept {
        return (fileHandle & diskHandleBit) != 0U;
    }

    std::filesystem::path interfaceDirectory_{};
    ui::InterfaceFileBackend embeddedBackend_{};
    Rml::FileHandle nextDiskHandleSequence_ = 1U;
    std::unordered_map<Rml::FileHandle, DiskFileHandleRecord> diskHandles_{};
};

} // namespace derivean::application::catalog
