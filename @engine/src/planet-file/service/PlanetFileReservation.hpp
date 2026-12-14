#pragma once

#include "planet-file/service/NativePlanetFile.hpp"

namespace derivean::engine::planetFile {

/// Owns the exclusive writer lock until publication or destruction.
class PlanetFileReservation {
  public:
    PlanetFileReservation(PlanetFileReservation&& other) noexcept;
    PlanetFileReservation(const PlanetFileReservation&) = delete;
    PlanetFileReservation& operator=(const PlanetFileReservation&) = delete;

  private:
    PlanetFileReservation(std::filesystem::path destination, NativePlanetFile writerLock) noexcept;

    friend std::expected<PlanetFileReservation, std::string> reservePlanetFile(const std::filesystem::path& path);
    friend std::expected<void, std::string> writePlanetFileAtomically(PlanetFileReservation reservation,
                                                                      std::span<const std::byte> bytes);

    std::filesystem::path destination_;
    NativePlanetFile writerLock_;
};

/// Acquire the slot without waiting for another writer. The parent directory must exist.
[[nodiscard]] std::expected<PlanetFileReservation, std::string> reservePlanetFile(const std::filesystem::path& path);

/// Publish to the reserved slot, releasing it on success or failure.
[[nodiscard]] std::expected<void, std::string> writePlanetFileAtomically(PlanetFileReservation reservation,
                                                                         std::span<const std::byte> bytes);

} // namespace derivean::engine::planetFile
