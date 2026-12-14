#pragma once
#include "planet-archive/constant/ArchiveLimits.hpp"
#include "planet-file/fn/PlanetFile.hpp"
#include "planet-run/RunExpectations.hpp"

namespace derivean::engine::test::planetRestart {
inline std::vector<std::byte> readSave(const std::filesystem::path& path) {
    return planetChecks::checked(planetFile::readPlanetFile(path, planetArchive::maximumArchiveBytes));
}

inline void writeSave(const std::filesystem::path& path, std::span<const std::byte> bytes) {
    planetChecks::accept(planetFile::writePlanetFileAtomically(path, bytes));
}
} // namespace derivean::engine::test::planetRestart
