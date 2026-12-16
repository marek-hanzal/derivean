#include "planet-file/CheckPlanetFile.hpp"
#include "planet-file/fn/PlanetFile.hpp"
#include "planet-file/service/PlanetFileReservation.hpp"

#include <algorithm>
#include <cstdio>
#include <exception>
#include <random>
#include <stdexcept>
#include <utility>

namespace derivean::engine::test {
bool checkPlanetWriteInterruption(const std::filesystem::path& directory);
bool checkPlanetArchiveContinuation();

namespace {
using planetFile::readPlanetFile;
using planetFile::reservePlanetFile;
using planetFile::writePlanetFileAtomically;

class TemporaryDirectory {
  public:
    TemporaryDirectory() {
        std::random_device random;
        const auto temporaryRoot = std::filesystem::temp_directory_path();
        for (int attempt = 0; attempt < 16; ++attempt) {
            path =
                temporaryRoot / ("derivean-planet-file-" + std::to_string(random()) + "-" + std::to_string(random()));
            if (std::filesystem::create_directory(path)) {
                return;
            }
        }
        throw std::runtime_error("unable to create an isolated test directory");
    }

    TemporaryDirectory(const TemporaryDirectory&) = delete;
    TemporaryDirectory& operator=(const TemporaryDirectory&) = delete;

    ~TemporaryDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }

    std::filesystem::path path;
};

bool require(bool condition, const char* message) {
    if (!condition) {
        std::fprintf(stderr, "Planet file | %s\n", message);
    }
    return condition;
}

bool checkReplacement(const std::filesystem::path& directory) {
    const auto path = directory / "nested" / "planet.drvplanet";
    const std::vector<std::byte> original(8 * 1024 * 1024 + 19, std::byte{0x19});
    const std::vector replacement{std::byte{0x02}, std::byte{0x00}, std::byte{0xff}};
    if (!require(!readPlanetFile(path, original.size()) && !std::filesystem::exists(path.parent_path()),
                 "a missing read should leave the parent directory absent") ||
        !require(writePlanetFileAtomically(path, original).has_value(), "first write should create the slot") ||
        !require(readPlanetFile(path, original.size()) == original, "maximum-sized read should return every byte") ||
        !require(!readPlanetFile(path, original.size() - 1), "a file above the byte limit should be rejected") ||
        !require(writePlanetFileAtomically(path, replacement).has_value(),
                 "replacement of an existing slot should succeed") ||
        !require(readPlanetFile(path, replacement.size()) == replacement,
                 "replacement should contain exactly the new bytes")) {
        return false;
    }
    const auto incompatibleDestination = path.parent_path() / "blocked.drvplanet";
    std::filesystem::create_directory(incompatibleDestination);
    const auto sentinel = incompatibleDestination / "kept";
    if (!require(writePlanetFileAtomically(sentinel, original).has_value(), "sentinel should be writable") ||
        !require(!writePlanetFileAtomically(incompatibleDestination, replacement),
                 "replacing a directory with a file should fail") ||
        !require(readPlanetFile(sentinel, original.size()) == original,
                 "failed rename should preserve the existing directory") ||
        !require(!readPlanetFile(incompatibleDestination, original.size()), "reading a directory should fail")) {
        return false;
    }
    const auto stagingFile = [](const auto& entry) {
        return entry.path().filename().string().starts_with(".derivean-planet-write.");
    };
    return require(std::ranges::none_of(std::filesystem::directory_iterator(path.parent_path()), stagingFile),
                   "finished or failed writes should leave no temporary siblings") &&
           require(writePlanetFileAtomically(path, {}).has_value() &&
                       readPlanetFile(path, 0) == std::vector<std::byte>{},
                   "empty file should round-trip with a zero byte limit");
}

bool checkReservation(const std::filesystem::path& directory) {
    const auto path = directory / "reserved.drvplanet";
    const auto missingParent = directory / "absent";
    const std::vector older{std::byte{1}};
    const std::vector newer{std::byte{2}};
    if (!require(!reservePlanetFile(missingParent / "planet.drvplanet") && !std::filesystem::exists(missingParent),
                 "reservation should leave a missing parent absent") ||
        !require(writePlanetFileAtomically(path, older).has_value(), "seed file for reservation should be writable")) {
        return false;
    }
    auto reservation = reservePlanetFile(path);
    if (!require(reservation.has_value(), "first request should acquire the slot before producing any bytes") ||
        !require(!reservePlanetFile(path) && !writePlanetFileAtomically(path, newer),
                 "competing requests should fail while the first has produced no bytes") ||
        !require(readPlanetFile(path, older.size()) == older,
                 "a reservation should leave the published file readable") ||
        !require(writePlanetFileAtomically(std::move(*reservation), older).has_value(),
                 "reserved publication should succeed")) {
        return false;
    }
    {
        const auto abandoned = reservePlanetFile(path);
        if (!require(abandoned.has_value(), "the slot should be immediately available after publication")) {
            return false;
        }
    }
    return require(writePlanetFileAtomically(path, newer).has_value(),
                   "abandoning a reservation should free the slot") &&
           require(!writePlanetFileAtomically(std::move(*reservation), older),
                   "a consumed reservation cannot overwrite a later save") &&
           require(readPlanetFile(path, newer.size()) == newer, "a later explicit save should remain published");
}

} // namespace

bool checkPlanetFile() {
    try {
        const TemporaryDirectory directory;
        const bool passed = checkReplacement(directory.path) && checkReservation(directory.path) &&
                            checkPlanetWriteInterruption(directory.path) && checkPlanetArchiveContinuation();
        if (passed) {
            std::puts("S09a | planet file bounds, replacement, contention and failure recovery PASS");
        }
        return passed;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "Planet file | %s\n", failure.what());
        return false;
    }
}

} // namespace derivean::engine::test
