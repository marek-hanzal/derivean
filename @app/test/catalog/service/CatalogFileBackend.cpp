#include "service/CatalogFileBackend.hpp"

#include "resource/fn/ApplicationResources.hpp"

#include <algorithm>
#include <cstring>
#include <fstream>
#include <string_view>

namespace derivean::application::catalog {

Rml::FileHandle CatalogFileBackend::Open(const Rml::String& resourcePath) {
    std::string_view lookupPath(resourcePath);
    while (!lookupPath.empty() && lookupPath.front() == '/') {
        lookupPath.remove_prefix(1U);
    }

    const std::filesystem::path diskPath = interfaceDirectory_ / std::filesystem::path(lookupPath);
    std::error_code filesystemError;
    if (std::filesystem::is_regular_file(diskPath, filesystemError)) {
        std::ifstream inputStream(diskPath, std::ios::binary | std::ios::ate);
        if (inputStream) {
            const std::streamsize byteCount = inputStream.tellg();
            if (byteCount > 0) {
                OpenStream stream{};
                stream.ownedBytes.resize(static_cast<std::size_t>(byteCount));
                inputStream.seekg(0, std::ios::beg);
                if (inputStream.read(reinterpret_cast<char*>(stream.ownedBytes.data()), byteCount)) {
                    stream.dataPointer = stream.ownedBytes.data();
                    stream.byteCount = stream.ownedBytes.size();
                    const Rml::FileHandle handle = nextHandleValue_++;
                    openStreams_.emplace(handle, std::move(stream));
                    return handle;
                }
            }
        }
    }

    const ApplicationResourceView embeddedView = findApplicationResource(lookupPath);
    if (embeddedView.isEmpty()) {
        return 0U;
    }
    const Rml::FileHandle handle = nextHandleValue_++;
    openStreams_.emplace(handle, OpenStream{
                                     .ownedBytes = {},
                                     .dataPointer = embeddedView.dataPointer,
                                     .byteCount = embeddedView.byteCount,
                                     .readOffset = 0U,
                                 });
    return handle;
}

void CatalogFileBackend::Close(Rml::FileHandle fileHandle) {
    openStreams_.erase(fileHandle);
}

std::size_t CatalogFileBackend::Read(void* destinationBuffer, std::size_t requestedBytes, Rml::FileHandle fileHandle) {
    const auto iterator = openStreams_.find(fileHandle);
    if (iterator == openStreams_.end() || destinationBuffer == nullptr) {
        return 0U;
    }
    OpenStream& stream = iterator->second;
    const std::size_t remainingBytes = stream.byteCount - stream.readOffset;
    const std::size_t bytesToCopy = std::min(requestedBytes, remainingBytes);
    if (bytesToCopy > 0U) {
        std::memcpy(destinationBuffer, stream.dataPointer + stream.readOffset, bytesToCopy);
        stream.readOffset += bytesToCopy;
    }
    return bytesToCopy;
}

bool CatalogFileBackend::Seek(Rml::FileHandle fileHandle, long offsetBytes, int originMode) {
    const auto iterator = openStreams_.find(fileHandle);
    if (iterator == openStreams_.end()) {
        return false;
    }
    OpenStream& stream = iterator->second;
    long targetOffset = 0;
    if (originMode == SEEK_SET) {
        targetOffset = offsetBytes;
    } else if (originMode == SEEK_CUR) {
        targetOffset = static_cast<long>(stream.readOffset) + offsetBytes;
    } else if (originMode == SEEK_END) {
        targetOffset = static_cast<long>(stream.byteCount) + offsetBytes;
    } else {
        return false;
    }
    if (targetOffset < 0 || static_cast<std::size_t>(targetOffset) > stream.byteCount) {
        return false;
    }
    stream.readOffset = static_cast<std::size_t>(targetOffset);
    return true;
}

std::size_t CatalogFileBackend::Tell(Rml::FileHandle fileHandle) {
    const auto iterator = openStreams_.find(fileHandle);
    return (iterator != openStreams_.end()) ? iterator->second.readOffset : 0U;
}

std::size_t CatalogFileBackend::Length(Rml::FileHandle fileHandle) {
    const auto iterator = openStreams_.find(fileHandle);
    return (iterator != openStreams_.end()) ? iterator->second.byteCount : 0U;
}

} // namespace derivean::application::catalog
