#pragma once

#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <span>
#include <string>

namespace derivean::engine::planetPersistence {

enum class MappedFileAccessPattern : std::uint8_t {
    Sequential = 0U,
    Random = 1U,
};

// Cross-platform RAII read-only memory-mapped file view (`mmap` on POSIX, `CreateFileMappingW`/`MapViewOfFile`
// on Windows, docs/credits.md) exposing zero-copy, zero-heap-allocation `std::span<const std::uint8_t>` slices.
class MappedReadOnlyFile final {
  public:
    MappedReadOnlyFile() noexcept = default;
    ~MappedReadOnlyFile() noexcept;

    MappedReadOnlyFile(const MappedReadOnlyFile&) = delete;
    MappedReadOnlyFile& operator=(const MappedReadOnlyFile&) = delete;

    MappedReadOnlyFile(MappedReadOnlyFile&& other) noexcept;
    MappedReadOnlyFile& operator=(MappedReadOnlyFile&& other) noexcept;

    [[nodiscard]] static std::expected<MappedReadOnlyFile, std::string> open(
        const std::filesystem::path& filePath,
        MappedFileAccessPattern accessPattern = MappedFileAccessPattern::Sequential);

    void close() noexcept;

    [[nodiscard]] bool isOpen() const noexcept {
        return open_;
    }

    [[nodiscard]] std::uint64_t sizeBytes() const noexcept {
        return static_cast<std::uint64_t>(mappedByteSize_);
    }

    [[nodiscard]] std::span<const std::uint8_t> bytes() const noexcept {
        return {mappedData_, mappedByteSize_};
    }

    // Overflow-safe bounds-checked zero-copy view over `[offsetBytes, offsetBytes + byteCount)`.
    [[nodiscard]] std::expected<std::span<const std::uint8_t>, std::string> slice(std::uint64_t offsetBytes,
                                                                                  std::uint64_t byteCount) const;

    // Advises the operating system virtual memory manager to prefault pages covering the requested byte range.
    void adviseRangeWillNeed(std::uint64_t offsetBytes, std::uint64_t byteCount) const noexcept;

  private:
    MappedReadOnlyFile(const std::uint8_t* mappedData, std::size_t mappedByteSize, bool open) noexcept;

    const std::uint8_t* mappedData_ = nullptr;
    std::size_t mappedByteSize_ = 0U;
    bool open_ = false;
};

} // namespace derivean::engine::planetPersistence
