#include "interface/service/CatalogFileBackend.hpp"

#include "resource/fn/CatalogResources.hpp"
#include "resource/fn/EmbeddedResources.hpp"

#include <cstdio>
#include <string_view>

namespace derivean::catalog {

CatalogFileBackend::CatalogFileBackend(std::filesystem::path interfaceDirectory)
    : interfaceDirectory_(std::move(interfaceDirectory)),
      embeddedBackend_(&findEmbeddedCatalogResource, &render::findEmbeddedRenderResource) {
}

Rml::FileHandle CatalogFileBackend::Open(const Rml::String& resourcePath) {
    std::string_view relativeLookupPath(resourcePath);
    while (!relativeLookupPath.empty() && relativeLookupPath.front() == '/') {
        relativeLookupPath.remove_prefix(1U);
    }

    if (!interfaceDirectory_.empty()) {
        const std::filesystem::path diskPath = interfaceDirectory_ / std::filesystem::path(relativeLookupPath);
        std::error_code filesystemError;
        if (std::filesystem::is_regular_file(diskPath, filesystemError)) {
            auto stream = std::make_unique<std::ifstream>(diskPath, std::ios::binary | std::ios::ate);
            if (stream && *stream) {
                const std::streamsize byteCount = stream->tellg();
                if (byteCount >= 0) {
                    stream->seekg(0, std::ios::beg);
                    const Rml::FileHandle handle = diskHandleBit | nextDiskHandleSequence_++;
                    diskHandles_.emplace(handle,
                                         DiskFileHandleRecord{std::move(stream), static_cast<std::size_t>(byteCount)});
                    return handle;
                }
            }
        }
    }
    return embeddedBackend_.Open(resourcePath);
}

void CatalogFileBackend::Close(Rml::FileHandle fileHandle) {
    if (isDiskHandle(fileHandle)) {
        diskHandles_.erase(fileHandle);
        return;
    }
    embeddedBackend_.Close(fileHandle);
}

std::size_t CatalogFileBackend::Read(void* destinationBuffer, std::size_t requestedBytes, Rml::FileHandle fileHandle) {
    if (!isDiskHandle(fileHandle)) {
        return embeddedBackend_.Read(destinationBuffer, requestedBytes, fileHandle);
    }
    const auto iterator = diskHandles_.find(fileHandle);
    if (iterator == diskHandles_.end() || destinationBuffer == nullptr) {
        return 0U;
    }
    std::ifstream& stream = *iterator->second.inputStream;
    stream.read(static_cast<char*>(destinationBuffer), static_cast<std::streamsize>(requestedBytes));
    const std::streamsize bytesRead = stream.gcount();
    if (stream.eof()) {
        stream.clear();
    }
    return bytesRead > 0 ? static_cast<std::size_t>(bytesRead) : 0U;
}

bool CatalogFileBackend::Seek(Rml::FileHandle fileHandle, long offsetBytes, int originMode) {
    if (!isDiskHandle(fileHandle)) {
        return embeddedBackend_.Seek(fileHandle, offsetBytes, originMode);
    }
    const auto iterator = diskHandles_.find(fileHandle);
    if (iterator == diskHandles_.end()) {
        return false;
    }
    std::ios_base::seekdir seekDirection = std::ios_base::beg;
    switch (originMode) {
    case SEEK_SET:
        seekDirection = std::ios_base::beg;
        break;
    case SEEK_CUR:
        seekDirection = std::ios_base::cur;
        break;
    case SEEK_END:
        seekDirection = std::ios_base::end;
        break;
    default:
        return false;
    }
    std::ifstream& stream = *iterator->second.inputStream;
    stream.clear();
    stream.seekg(static_cast<std::streamoff>(offsetBytes), seekDirection);
    return !stream.fail();
}

std::size_t CatalogFileBackend::Tell(Rml::FileHandle fileHandle) {
    if (!isDiskHandle(fileHandle)) {
        return embeddedBackend_.Tell(fileHandle);
    }
    const auto iterator = diskHandles_.find(fileHandle);
    if (iterator == diskHandles_.end()) {
        return 0U;
    }
    const std::streampos position = iterator->second.inputStream->tellg();
    return position >= 0 ? static_cast<std::size_t>(position) : 0U;
}

std::size_t CatalogFileBackend::Length(Rml::FileHandle fileHandle) {
    if (!isDiskHandle(fileHandle)) {
        return embeddedBackend_.Length(fileHandle);
    }
    const auto iterator = diskHandles_.find(fileHandle);
    return iterator != diskHandles_.end() ? iterator->second.totalByteCount : 0U;
}

} // namespace derivean::catalog
