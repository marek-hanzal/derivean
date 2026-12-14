#include "planet-file/fn/PlanetFile.hpp"
#include "planet-file/service/PlanetFileReservation.hpp"

#include <algorithm>
#include <array>
#include <new>
#include <utility>

namespace derivean::engine::planetFile {
namespace {
constexpr std::size_t transferChunkBytes = 8 * 1024 * 1024;

bool validDestination(const std::filesystem::path& path) {
    const auto filename = path.filename();
    return !filename.empty() && filename != "." && filename != "..";
}
} // namespace

PlanetFileReservation::PlanetFileReservation(std::filesystem::path destination, NativePlanetFile writerLock) noexcept
    : destination_(std::move(destination)), writerLock_(std::move(writerLock)) {
}

PlanetFileReservation::PlanetFileReservation(PlanetFileReservation&& other) noexcept
    : destination_(std::exchange(other.destination_, {})), writerLock_(std::move(other.writerLock_)) {
}

std::expected<std::vector<std::byte>, std::string> readPlanetFile(const std::filesystem::path& path,
                                                                  std::size_t maximumBytes) {
    const auto file = NativePlanetFile::openForReading(path);
    if (!file) {
        return std::unexpected(file.error());
    }
    const auto size = file->size();
    if (!size) {
        return std::unexpected(size.error());
    }
    std::vector<std::byte> bytes;
    if (*size > maximumBytes || *size > bytes.max_size()) {
        return std::unexpected("Planet file exceeds the byte limit");
    }
    try {
        bytes.resize(static_cast<std::size_t>(*size));
    } catch (const std::bad_alloc&) {
        return std::unexpected("Unable to allocate memory for the planet file");
    }
    std::span remaining(bytes);
    while (!remaining.empty()) {
        const auto count = file->read(remaining.first(std::min(remaining.size(), transferChunkBytes)));
        if (!count) {
            return std::unexpected(count.error());
        }
        if (*count == 0) {
            return std::unexpected("Planet file ended before its reported size");
        }
        remaining = remaining.subspan(*count);
    }
    std::array<std::byte, 1> trailingByte;
    const auto extra = file->read(trailingByte);
    if (!extra) {
        return std::unexpected(extra.error());
    }
    if (*extra != 0) {
        return std::unexpected("Planet file grew during reading");
    }
    return bytes;
}

std::expected<PlanetFileReservation, std::string> reservePlanetFile(const std::filesystem::path& path) {
    if (!validDestination(path)) {
        return std::unexpected("Planet file needs a destination filename");
    }
    auto lock = NativePlanetFile::lockForWriting(path);
    if (!lock) {
        return std::unexpected(lock.error());
    }
    return PlanetFileReservation(path, std::move(*lock));
}

std::expected<void, std::string> writePlanetFileAtomically(const std::filesystem::path& path,
                                                           std::span<const std::byte> bytes) {
    if (!validDestination(path)) {
        return std::unexpected("Planet file needs a destination filename");
    }
    const auto directory = path.parent_path();
    if (!directory.empty()) {
        std::error_code error;
        std::filesystem::create_directories(directory, error);
        if (error) {
            return std::unexpected("Unable to create the planet file directory: " + error.message());
        }
    }
    auto reservation = reservePlanetFile(path);
    if (!reservation) {
        return std::unexpected(reservation.error());
    }
    return writePlanetFileAtomically(std::move(*reservation), bytes);
}

std::expected<void, std::string> writePlanetFileAtomically(PlanetFileReservation reservation,
                                                           std::span<const std::byte> bytes) {
    if (reservation.destination_.empty()) {
        return std::unexpected("Planet file write requires an active reservation");
    }
    auto file = NativePlanetFile::createTemporary(reservation.destination_.parent_path());
    if (!file) {
        return std::unexpected(file.error());
    }
    while (!bytes.empty()) {
        const auto count = file->write(bytes.first(std::min(bytes.size(), transferChunkBytes)));
        if (!count) {
            return std::unexpected(count.error());
        }
        if (*count == 0) {
            return std::unexpected("Planet file write made no progress");
        }
        bytes = bytes.subspan(*count);
    }
    return file->publish(reservation.destination_);
}

} // namespace derivean::engine::planetFile
