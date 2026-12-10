#include "ui/service/InterfaceFileBackend.hpp"

#include "resource/fn/ApplicationResources.hpp"

#include <algorithm>
#include <cstdio>
#include <cstring>

namespace derivean::application::ui {

Rml::FileHandle InterfaceFileBackend::Open(const Rml::String& resourcePath) {
    std::string_view lookupPath(resourcePath);
    while (!lookupPath.empty() && lookupPath.front() == '/') {
        lookupPath.remove_prefix(1);
    }
    const ApplicationResourceView resourceView = findApplicationResource(lookupPath);
    if (resourceView.isEmpty()) {
        return 0;
    }
    const Rml::FileHandle assignedHandle = nextHandleValue_++;
    openStreams_[assignedHandle] = OpenEmbeddedStream{
        resourceView.dataPointer,
        resourceView.byteCount,
        0,
    };
    return assignedHandle;
}

void InterfaceFileBackend::Close(Rml::FileHandle fileHandle) {
    openStreams_.erase(fileHandle);
}

std::size_t InterfaceFileBackend::Read(void* destinationBuffer, std::size_t requestedBytes,
                                       Rml::FileHandle fileHandle) {
    const auto streamIterator = openStreams_.find(fileHandle);
    if (streamIterator == openStreams_.end() || destinationBuffer == nullptr) {
        return 0;
    }
    OpenEmbeddedStream& stream = streamIterator->second;
    const std::size_t remainingBytes = stream.byteCount - stream.readOffset;
    const std::size_t bytesToCopy = std::min(requestedBytes, remainingBytes);
    if (bytesToCopy > 0) {
        std::memcpy(destinationBuffer, stream.dataPointer + stream.readOffset, bytesToCopy);
        stream.readOffset += bytesToCopy;
    }
    return bytesToCopy;
}

bool InterfaceFileBackend::Seek(Rml::FileHandle fileHandle, long offsetBytes, int originMode) {
    const auto streamIterator = openStreams_.find(fileHandle);
    if (streamIterator == openStreams_.end()) {
        return false;
    }
    OpenEmbeddedStream& stream = streamIterator->second;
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

std::size_t InterfaceFileBackend::Tell(Rml::FileHandle fileHandle) {
    const auto streamIterator = openStreams_.find(fileHandle);
    return (streamIterator != openStreams_.end()) ? streamIterator->second.readOffset : 0;
}

std::size_t InterfaceFileBackend::Length(Rml::FileHandle fileHandle) {
    const auto streamIterator = openStreams_.find(fileHandle);
    return (streamIterator != openStreams_.end()) ? streamIterator->second.byteCount : 0;
}

} // namespace derivean::application::ui
