#include "world-archive/service/CheckpointFile.hpp"
#include "world-archive/fn/Encoding.hpp"

#include <atomic>
#include <chrono>
#include <cstddef>
#include <system_error>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <fcntl.h>
#include <io.h>
#include <windows.h>
#else
#include <unistd.h>
#endif

namespace derivean::world::archive {
namespace {

// Offset-bound damage check. Only the multiplier comes from RFC 9923 (credits, Checkpoint storage).
std::uint64_t checksum(std::span<const std::byte> bytes, std::uint64_t position) {
    auto result = position ^ static_cast<std::uint64_t>(bytes.size());
    const auto mix = [&](std::uint64_t word) {
        result = std::rotl(result + word, 23) * 1099511628211ULL;
    };
    while (bytes.size() >= 8) {
        std::uint64_t word{};
        std::memcpy(&word, bytes.data(), 8);
        mix(word);
        bytes = bytes.subspan(8);
    }
    if (!bytes.empty()) {
        std::uint64_t tail{};
        std::memcpy(&tail, bytes.data(), bytes.size());
        mix(tail);
    }
    return result;
}

#ifdef _WIN32
// The target may be the source of the current inventory. POSIX rename keeps existing
// readers on their original generation (Microsoft FILE_RENAME_INFO, see credits).
void replaceGeneration(const std::filesystem::path& staged, const std::filesystem::path& destination) {
    const auto name = std::filesystem::absolute(destination).native();
    require(name.size() <= (std::numeric_limits<DWORD>::max() - sizeof(FILE_RENAME_INFO)) / sizeof(wchar_t),
            "Checkpoint path too long");
    const auto length = static_cast<DWORD>(name.size() * sizeof(wchar_t));
    const auto size = static_cast<DWORD>(sizeof(FILE_RENAME_INFO) + length);
    auto storage = std::make_unique<std::byte[]>(size);
    auto* information = reinterpret_cast<FILE_RENAME_INFO*>(storage.get());
    information->Flags = FILE_RENAME_FLAG_REPLACE_IF_EXISTS | FILE_RENAME_FLAG_POSIX_SEMANTICS;
    information->RootDirectory = nullptr;
    information->FileNameLength = length;
    std::memcpy(storage.get() + offsetof(FILE_RENAME_INFO, FileName), name.c_str(), length + sizeof(wchar_t));

    HANDLE file = CreateFileW(staged.c_str(), DELETE, FILE_SHARE_READ | FILE_SHARE_DELETE, nullptr, OPEN_EXISTING,
                              FILE_ATTRIBUTE_NORMAL, nullptr);
    require(file != INVALID_HANDLE_VALUE, "Cannot open sealed checkpoint for replacement");
    const std::unique_ptr<void, decltype(&CloseHandle)> handle(file, CloseHandle);
    if (!SetFileInformationByHandle(handle.get(), FileRenameInfoEx, information, size)) {
        throw std::system_error(static_cast<int>(GetLastError()), std::system_category(), "Checkpoint replacement");
    }
}
#endif

std::FILE* openGeneration(const std::filesystem::path& path) {
#ifdef _WIN32
    // Allow replacing the name while this version is being streamed (see credits).
    HANDLE file = CreateFileW(path.c_str(), GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_DELETE, nullptr, OPEN_EXISTING,
                              FILE_ATTRIBUTE_NORMAL, nullptr);
    if (file == INVALID_HANDLE_VALUE) {
        return nullptr;
    }
    const int descriptor = _open_osfhandle(reinterpret_cast<std::intptr_t>(file), _O_RDONLY | _O_BINARY);
    if (descriptor == -1) {
        CloseHandle(file);
        return nullptr;
    }
    auto* stream = _fdopen(descriptor, "rb");
    if (!stream) {
        _close(descriptor);
    }
    return stream;
#else
    return std::fopen(path.c_str(), "rb");
#endif
}
} // namespace

PendingFile::PendingFile(const std::filesystem::path& path) : destination(path), temporary(path) {
    static std::atomic_uint64_t sequence{};
    temporary += ".pending-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + "-" +
                 std::to_string(++sequence);
#ifdef _WIN32
    handle.reset(_wfopen(temporary.c_str(), L"wbx"));
#else
    handle.reset(std::fopen(temporary.c_str(), "wbx"));
#endif
    require(handle != nullptr, "Cannot create pending checkpoint");
}

PendingFile::~PendingFile() {
    handle.reset();
    if (!temporary.empty()) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
    }
}

void PendingFile::append(std::span<const std::byte> bytes) {
    const std::array<std::uint64_t, 2> header{bytes.size(), checksum(bytes, offset)};
    require(!bytes.empty() && std::fwrite(header.data(), sizeof(header), 1, handle.get()) == 1 &&
                std::fwrite(bytes.data(), bytes.size(), 1, handle.get()) == 1,
            "Checkpoint write failed");
    offset += sizeof(header) + bytes.size();
}

const std::filesystem::path& PendingFile::seal() {
    require(std::fflush(handle.get()) == 0, "Checkpoint flush failed");
#ifdef _WIN32
    require(_commit(_fileno(handle.get())) == 0, "Checkpoint synchronization failed");
#else
    require(::fsync(fileno(handle.get())) == 0, "Checkpoint synchronization failed");
#endif
    require(std::fclose(handle.release()) == 0, "Checkpoint close failed");
    return temporary;
}

void PendingFile::publish() {
    require(!handle && !temporary.empty(), "Pending checkpoint is not sealed");
    // Same-directory replacement, never unlink the previous checkpoint first.
#ifdef _WIN32
    replaceGeneration(temporary, destination);
#else
    std::filesystem::rename(temporary, destination);
#endif
    temporary.clear();
}

CheckpointFile::CheckpointFile(const std::filesystem::path& path) : handle(openGeneration(path), std::fclose) {
    require(handle != nullptr, "Cannot open checkpoint");
#ifdef _WIN32
    const auto size = _filelengthi64(_fileno(handle.get()));
#else
    require(fseeko(handle.get(), 0, SEEK_END) == 0, "Cannot seek checkpoint");
    const auto size = ftello(handle.get());
#endif
    require(size > 0, "Empty checkpoint");
    length = static_cast<std::uint64_t>(size);
}

std::vector<std::byte> CheckpointFile::read(std::uint64_t& offset) {
    std::array<std::uint64_t, 2> header{};
    require(offset <= length && length - offset >= sizeof(header), "Missing checkpoint section");
#ifdef _WIN32
    const int status = _fseeki64(handle.get(), static_cast<std::int64_t>(offset), SEEK_SET);
#else
    const int status = fseeko(handle.get(), static_cast<off_t>(offset), SEEK_SET);
#endif
    require(status == 0 && std::fread(header.data(), sizeof(header), 1, handle.get()) == 1 && header[0] &&
                header[0] <= length - offset - sizeof(header),
            "Incomplete checkpoint section");
    std::vector<std::byte> bytes(header[0]);
    require(std::fread(bytes.data(), bytes.size(), 1, handle.get()) == 1 && checksum(bytes, offset) == header[1],
            "Damaged checkpoint section");
    offset += sizeof(header) + bytes.size();
    return bytes;
}
} // namespace derivean::world::archive
