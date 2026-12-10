#pragma once

#include <RmlUi/Core/FileInterface.h>
#include <cstddef>
#include <cstdint>
#include <unordered_map>

namespace derivean::application::ui {

class InterfaceFileBackend final : public Rml::FileInterface {
  public:
    Rml::FileHandle Open(const Rml::String& resourcePath) override;
    void Close(Rml::FileHandle fileHandle) override;
    std::size_t Read(void* destinationBuffer, std::size_t requestedBytes, Rml::FileHandle fileHandle) override;
    bool Seek(Rml::FileHandle fileHandle, long offsetBytes, int originMode) override;
    std::size_t Tell(Rml::FileHandle fileHandle) override;
    std::size_t Length(Rml::FileHandle fileHandle) override;

  private:
    struct OpenEmbeddedStream {
        const std::uint8_t* dataPointer = nullptr;
        std::size_t byteCount = 0;
        std::size_t readOffset = 0;
    };

    Rml::FileHandle nextHandleValue_ = 1;
    std::unordered_map<Rml::FileHandle, OpenEmbeddedStream> openStreams_;
};

} // namespace derivean::application::ui
