#pragma once

#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <span>
#include <string>

namespace derivean::engine::planetFile {

#if defined(_WIN32)
using NativePlanetFileHandle = void*;
#else
using NativePlanetFileHandle = int;
#endif

// Owns an open file or lock, and removes only its own unpublished temporary file.
class NativePlanetFile {
  public:
    [[nodiscard]] static std::expected<NativePlanetFile, std::string> openForReading(const std::filesystem::path& path);
    [[nodiscard]] static std::expected<NativePlanetFile, std::string> lockForWriting(const std::filesystem::path& path);
    [[nodiscard]] static std::expected<NativePlanetFile, std::string> createTemporary(
        const std::filesystem::path& directory);

    NativePlanetFile(const NativePlanetFile&) = delete;
    NativePlanetFile& operator=(const NativePlanetFile&) = delete;
    NativePlanetFile(NativePlanetFile&& other) noexcept;
    ~NativePlanetFile();

    [[nodiscard]] std::expected<std::uintmax_t, std::string> size() const;
    [[nodiscard]] std::expected<std::size_t, std::string> read(std::span<std::byte> bytes) const;
    [[nodiscard]] std::expected<std::size_t, std::string> write(std::span<const std::byte> bytes) const;
    [[nodiscard]] std::expected<void, std::string> publish(const std::filesystem::path& destination);

  private:
    explicit NativePlanetFile(NativePlanetFileHandle handle,
                              std::filesystem::path::string_type temporaryName = {}) noexcept;

    NativePlanetFileHandle handle_;
    std::filesystem::path::string_type temporaryName_;
};

} // namespace derivean::engine::planetFile
