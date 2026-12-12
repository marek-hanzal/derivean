#pragma once
#include <cstdio>
#include <filesystem>
#include <memory>
#include <span>
#include <vector>

namespace derivean::world::archive {

using FileHandle = std::unique_ptr<std::FILE, decltype(&std::fclose)>;

// A new generation is never built in the currently published file.
class PendingFile {
  public:
    explicit PendingFile(const std::filesystem::path& destination);
    ~PendingFile();
    void append(std::span<const std::byte> bytes);

    [[nodiscard]] std::uint64_t position() const {
        return offset;
    }

    [[nodiscard]] const std::filesystem::path& seal();
    void publish();

  private:
    std::filesystem::path destination;
    std::filesystem::path temporary;
    FileHandle handle{nullptr, std::fclose};
    std::uint64_t offset{};
};

// The handle keeps the original generation alive across atomic replacement.
class CheckpointFile {
  public:
    explicit CheckpointFile(const std::filesystem::path& path);
    [[nodiscard]] std::vector<std::byte> read(std::uint64_t& offset);

    [[nodiscard]] bool atEnd(std::uint64_t offset) const {
        return offset == length;
    }

  private:
    FileHandle handle{nullptr, std::fclose};
    std::uint64_t length{};
};
} // namespace derivean::world::archive
