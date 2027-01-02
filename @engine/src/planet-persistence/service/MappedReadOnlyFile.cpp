#include "planet-persistence/service/MappedReadOnlyFile.hpp"

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <format>
#include <limits>
#include <utility>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace derivean::engine::planetPersistence {
namespace {

#ifdef _WIN32
class ScopedWindowsHandle final {
  public:
    explicit ScopedWindowsHandle(HANDLE nativeHandle) noexcept : nativeHandle_(nativeHandle) {
    }

    ~ScopedWindowsHandle() noexcept {
        if (nativeHandle_ != nullptr && nativeHandle_ != INVALID_HANDLE_VALUE) {
            CloseHandle(nativeHandle_);
        }
    }

    ScopedWindowsHandle(const ScopedWindowsHandle&) = delete;
    ScopedWindowsHandle& operator=(const ScopedWindowsHandle&) = delete;

    [[nodiscard]] HANDLE get() const noexcept {
        return nativeHandle_;
    }

  private:
    HANDLE nativeHandle_ = nullptr;
};
#else
class ScopedFileDescriptor final {
  public:
    explicit ScopedFileDescriptor(int fileDescriptor) noexcept : fileDescriptor_(fileDescriptor) {
    }

    ~ScopedFileDescriptor() noexcept {
        if (fileDescriptor_ >= 0) {
            ::close(fileDescriptor_);
        }
    }

    ScopedFileDescriptor(const ScopedFileDescriptor&) = delete;
    ScopedFileDescriptor& operator=(const ScopedFileDescriptor&) = delete;

    [[nodiscard]] int get() const noexcept {
        return fileDescriptor_;
    }

  private:
    int fileDescriptor_ = -1;
};

[[nodiscard]] std::size_t queryOperatingSystemPageByteSize() noexcept {
    static const std::size_t cachedPageByteSize = []() noexcept -> std::size_t {
        const long queried = ::sysconf(_SC_PAGESIZE);
        if (queried <= 0) {
            return 4096U;
        }
        return static_cast<std::size_t>(queried);
    }();
    return cachedPageByteSize;
}
#endif

} // namespace

MappedReadOnlyFile::MappedReadOnlyFile(const std::uint8_t* mappedData, std::size_t mappedByteSize, bool open) noexcept
    : mappedData_(mappedData), mappedByteSize_(mappedByteSize), open_(open) {
}

MappedReadOnlyFile::~MappedReadOnlyFile() noexcept {
    close();
}

MappedReadOnlyFile::MappedReadOnlyFile(MappedReadOnlyFile&& other) noexcept
    : mappedData_(std::exchange(other.mappedData_, nullptr)), mappedByteSize_(std::exchange(other.mappedByteSize_, 0U)),
      open_(std::exchange(other.open_, false)) {
}

MappedReadOnlyFile& MappedReadOnlyFile::operator=(MappedReadOnlyFile&& other) noexcept {
    if (this != &other) {
        close();
        mappedData_ = std::exchange(other.mappedData_, nullptr);
        mappedByteSize_ = std::exchange(other.mappedByteSize_, 0U);
        open_ = std::exchange(other.open_, false);
    }
    return *this;
}

std::expected<MappedReadOnlyFile, std::string> MappedReadOnlyFile::open(const std::filesystem::path& filePath,
                                                                        MappedFileAccessPattern accessPattern) {
    if (filePath.empty()) {
        return std::unexpected("Cannot memory-map an empty file path");
    }

#ifdef _WIN32
    const DWORD accessHint =
        accessPattern == MappedFileAccessPattern::Sequential ? FILE_FLAG_SEQUENTIAL_SCAN : FILE_FLAG_RANDOM_ACCESS;
    const ScopedWindowsHandle fileHandle{CreateFileW(filePath.c_str(), GENERIC_READ,
                                                     FILE_SHARE_READ | FILE_SHARE_DELETE, nullptr, OPEN_EXISTING,
                                                     FILE_ATTRIBUTE_NORMAL | accessHint, nullptr)};
    if (fileHandle.get() == INVALID_HANDLE_VALUE) {
        return std::unexpected(std::format("Failed to open '{}' for memory mapping", filePath.string()));
    }
    BY_HANDLE_FILE_INFORMATION fileInformation{};
    if (GetFileInformationByHandle(fileHandle.get(), &fileInformation) == 0) {
        return std::unexpected(std::format("Failed to query metadata for '{}'", filePath.string()));
    }
    if ((fileInformation.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) != 0U) {
        return std::unexpected(std::format("Cannot memory-map directory '{}'", filePath.string()));
    }
    LARGE_INTEGER fileSize{};
    if (GetFileSizeEx(fileHandle.get(), &fileSize) == 0 || fileSize.QuadPart < 0) {
        return std::unexpected(std::format("Failed to determine byte size of '{}'", filePath.string()));
    }
    const auto fileSizeBytes = static_cast<std::uint64_t>(fileSize.QuadPart);
    if (fileSizeBytes == 0U) {
        return MappedReadOnlyFile{nullptr, 0U, true};
    }
    if (fileSizeBytes > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
        return std::unexpected(std::format("File '{}' exceeds process virtual address space", filePath.string()));
    }
    const ScopedWindowsHandle mappingHandle{
        CreateFileMappingW(fileHandle.get(), nullptr, PAGE_READONLY, 0U, 0U, nullptr)};
    if (mappingHandle.get() == nullptr) {
        return std::unexpected(std::format("Failed to create file mapping for '{}'", filePath.string()));
    }
    void* const mappedPointer = MapViewOfFile(mappingHandle.get(), FILE_MAP_READ, 0U, 0U, 0U);
    if (mappedPointer == nullptr) {
        return std::unexpected(std::format("Failed to map read-only view of '{}'", filePath.string()));
    }
    return MappedReadOnlyFile{static_cast<const std::uint8_t*>(mappedPointer), static_cast<std::size_t>(fileSizeBytes),
                              true};
#else
    const ScopedFileDescriptor fileDescriptor{::open(filePath.c_str(), O_RDONLY | O_CLOEXEC)};
    if (fileDescriptor.get() < 0) {
        return std::unexpected(
            std::format("Failed to open '{}' for memory mapping: {}", filePath.string(), std::strerror(errno)));
    }
    struct stat fileStatus{};
    if (::fstat(fileDescriptor.get(), &fileStatus) != 0) {
        return std::unexpected(
            std::format("Failed to inspect '{}' for memory mapping: {}", filePath.string(), std::strerror(errno)));
    }
    if (!S_ISREG(fileStatus.st_mode)) {
        return std::unexpected(std::format("Cannot memory-map non-regular file '{}'", filePath.string()));
    }
    if (fileStatus.st_size < 0) {
        return std::unexpected(std::format("Invalid negative byte size reported for '{}'", filePath.string()));
    }
    const auto fileSizeBytes = static_cast<std::uint64_t>(fileStatus.st_size);
    if (fileSizeBytes == 0U) {
        return MappedReadOnlyFile{nullptr, 0U, true};
    }
    if (fileSizeBytes > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
        return std::unexpected(std::format("File '{}' exceeds process virtual address space", filePath.string()));
    }
    const auto mappedByteSize = static_cast<std::size_t>(fileSizeBytes);
    void* const mappedPointer = ::mmap(nullptr, mappedByteSize, PROT_READ, MAP_PRIVATE, fileDescriptor.get(), 0);
    if (mappedPointer == MAP_FAILED) {
        return std::unexpected(std::format("Failed to memory-map '{}': {}", filePath.string(), std::strerror(errno)));
    }
    const int adviceFlag = accessPattern == MappedFileAccessPattern::Sequential ? MADV_SEQUENTIAL : MADV_RANDOM;
    static_cast<void>(::madvise(mappedPointer, mappedByteSize, adviceFlag));
    return MappedReadOnlyFile{static_cast<const std::uint8_t*>(mappedPointer), mappedByteSize, true};
#endif
}

void MappedReadOnlyFile::close() noexcept {
    if (mappedData_ != nullptr && mappedByteSize_ > 0U) {
#ifdef _WIN32
        UnmapViewOfFile(mappedData_);
#else
        static_cast<void>(::munmap(const_cast<std::uint8_t*>(mappedData_), mappedByteSize_));
#endif
    }
    mappedData_ = nullptr;
    mappedByteSize_ = 0U;
    open_ = false;
}

std::expected<std::span<const std::uint8_t>, std::string> MappedReadOnlyFile::slice(std::uint64_t offsetBytes,
                                                                                    std::uint64_t byteCount) const {
    if (!open_) {
        return std::unexpected("Cannot slice an unopened memory-mapped file");
    }
    const auto totalFileSizeBytes = static_cast<std::uint64_t>(mappedByteSize_);
    if (offsetBytes > totalFileSizeBytes || byteCount > (totalFileSizeBytes - offsetBytes)) {
        return std::unexpected("Requested byte slice exceeds memory-mapped file bounds");
    }
    if (byteCount == 0U) {
        return std::span<const std::uint8_t>{};
    }
    return std::span<const std::uint8_t>{mappedData_ + static_cast<std::size_t>(offsetBytes),
                                         static_cast<std::size_t>(byteCount)};
}

void MappedReadOnlyFile::adviseRangeWillNeed(std::uint64_t offsetBytes, std::uint64_t byteCount) const noexcept {
    if (!open_ || mappedData_ == nullptr || byteCount == 0U || offsetBytes >= mappedByteSize_) {
        return;
    }
#ifdef _WIN32
    static_cast<void>(offsetBytes);
    static_cast<void>(byteCount);
#else
    const std::uint64_t remainingBytes = static_cast<std::uint64_t>(mappedByteSize_) - offsetBytes;
    const auto clampedByteCount = static_cast<std::size_t>(std::min(byteCount, remainingBytes));
    const std::size_t pageByteSize = queryOperatingSystemPageByteSize();
    const auto startOffset = static_cast<std::size_t>(offsetBytes);
    const std::size_t alignedStartOffset = (startOffset / pageByteSize) * pageByteSize;
    const std::size_t alignedByteLength = (startOffset - alignedStartOffset) + clampedByteCount;
    static_cast<void>(
        ::madvise(const_cast<std::uint8_t*>(mappedData_ + alignedStartOffset), alignedByteLength, MADV_WILLNEED));
#endif
}

} // namespace derivean::engine::planetPersistence
