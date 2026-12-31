#include "planet-storage/fn/ResolvePlanetStoragePaths.hpp"

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/PlanetArchiveIo.hpp"

#include <SDL3/SDL_filesystem.h>
#include <SDL3/SDL_stdinc.h>
#include <algorithm>
#include <cstdlib>
#include <set>
#include <system_error>

namespace derivean::application {
namespace {

using namespace engine::planetPersistence;

[[nodiscard]] std::optional<std::filesystem::path> readStorageEnvironmentOverride() {
    const char* const environmentValue = std::getenv("DERIVEAN_PLANET_STORAGE_DIRECTORY");
    if (environmentValue != nullptr && environmentValue[0] != '\0') {
        return std::filesystem::path(environmentValue);
    }
    return std::nullopt;
}

[[nodiscard]] std::expected<void, std::string> validateExplicitArchivePath(const std::filesystem::path& archivePath) {
    const std::string rawString = archivePath.string();
    if (rawString.empty()) {
        return std::unexpected("Planet archive path cannot be empty");
    }
    if (rawString.find('\0') != std::string::npos) {
        return std::unexpected("Planet archive path contains an invalid null byte");
    }
    if (archivePath.extension() != planetArchiveFileExtension) {
        return std::unexpected("Planet archive path must use the '.drvplanet' file extension");
    }
    return {};
}

void scanDirectoryForPlanetArchives(const std::filesystem::path& directory, bool treatStemAsSlot,
                                    std::set<std::filesystem::path>& visitedPaths,
                                    std::vector<DiscoveredPlanetArchive>& discoveredOut) {
    std::error_code statusError;
    if (!std::filesystem::exists(directory, statusError) || !std::filesystem::is_directory(directory, statusError)) {
        return;
    }
    std::error_code iteratorError;
    for (const auto& entry : std::filesystem::directory_iterator(directory, iteratorError)) {
        if (iteratorError) {
            break;
        }
        std::error_code fileError;
        if (!entry.is_regular_file(fileError)) {
            continue;
        }
        const std::filesystem::path& path = entry.path();
        if (path.extension() != planetArchiveFileExtension) {
            continue;
        }
        std::error_code canonicalError;
        const std::filesystem::path normalized = std::filesystem::weakly_canonical(path, canonicalError);
        const std::filesystem::path uniqueKey = canonicalError ? path : normalized;
        if (!visitedPaths.insert(uniqueKey).second) {
            continue;
        }
        auto summary = inspectPlanetArchive(path);
        if (!summary) {
            continue;
        }
        const std::string stem = path.stem().string();
        std::optional<std::string> slotName;
        if (treatStemAsSlot && validatePlanetStorageSlotName(stem).has_value()) {
            slotName = stem;
        }
        discoveredOut.push_back(DiscoveredPlanetArchive{
            .displayName = stem,
            .slotName = std::move(slotName),
            .summary = std::move(*summary),
        });
    }
}

} // namespace

std::filesystem::path resolvePlanetStorageDirectory(const std::optional<std::filesystem::path>& overrideDirectory) {
    if (overrideDirectory.has_value() && !overrideDirectory->empty()) {
        return *overrideDirectory;
    }
    if (auto environmentDirectory = readStorageEnvironmentOverride(); environmentDirectory.has_value()) {
        return *environmentDirectory;
    }
    char* const preferencePath = SDL_GetPrefPath("DeRivean", "DeRivean");
    if (preferencePath != nullptr) {
        std::filesystem::path resolved = std::filesystem::path(preferencePath) / "planets";
        SDL_free(preferencePath);
        return resolved;
    }
    return std::filesystem::path(".out") / "planets";
}

std::expected<ResolvedPlanetStoragePaths, std::string> resolvePlanetStoragePaths(
    const PlanetStorageTarget& target, const std::optional<std::filesystem::path>& overrideDirectory) {
    if (target.slotName.has_value() && target.archivePath.has_value()) {
        return std::unexpected("Specify either a named planet slot or an explicit archive path, not both");
    }
    const std::filesystem::path storageDirectory = resolvePlanetStorageDirectory(overrideDirectory);
    if (target.archivePath.has_value()) {
        if (auto validPath = validateExplicitArchivePath(*target.archivePath); !validPath) {
            return std::unexpected(std::move(validPath.error()));
        }
        return ResolvedPlanetStoragePaths{
            .archivePath = *target.archivePath,
            .slotSessionPath = std::nullopt,
            .usesNamedSlot = false,
        };
    }

    const std::string slotName =
        target.slotName.has_value() ? *target.slotName : std::string(defaultPlanetStorageSlotName);
    if (auto validSlot = validatePlanetStorageSlotName(slotName); !validSlot) {
        return std::unexpected(std::move(validSlot.error()));
    }
    return ResolvedPlanetStoragePaths{
        .archivePath = storageDirectory / (slotName + std::string(planetArchiveFileExtension)),
        .slotSessionPath = storageDirectory / (slotName + std::string(playerSessionFileExtension)),
        .usesNamedSlot = true,
    };
}

std::filesystem::path resolveSessionPathForArchive(const ResolvedPlanetStoragePaths& resolvedPaths,
                                                   const std::array<std::uint8_t, 32>& planetIdentityHash,
                                                   const std::optional<std::filesystem::path>& overrideDirectory) {
    if (resolvedPaths.slotSessionPath.has_value()) {
        return *resolvedPaths.slotSessionPath;
    }
    const std::filesystem::path storageDirectory = resolvePlanetStorageDirectory(overrideDirectory);
    return storageDirectory / "sessions" /
           (formatSha256Hexadecimal(planetIdentityHash) + std::string(playerSessionFileExtension));
}

std::vector<DiscoveredPlanetArchive> discoverAvailablePlanetArchives(
    const std::optional<std::filesystem::path>& overrideDirectory) {
    std::vector<DiscoveredPlanetArchive> discovered;
    std::set<std::filesystem::path> visitedPaths;

    const std::filesystem::path primaryDirectory = resolvePlanetStorageDirectory(overrideDirectory);
    scanDirectoryForPlanetArchives(primaryDirectory, true, visitedPaths, discovered);

    const bool isolatedStorage = overrideDirectory.has_value() || readStorageEnvironmentOverride().has_value();
    if (!isolatedStorage) {
        scanDirectoryForPlanetArchives(std::filesystem::path(".out") / "planets", false, visitedPaths, discovered);
    }

    std::ranges::sort(discovered, [](const DiscoveredPlanetArchive& left, const DiscoveredPlanetArchive& right) {
        const bool leftIsQuickSave = left.slotName == defaultPlanetStorageSlotName;
        const bool rightIsQuickSave = right.slotName == defaultPlanetStorageSlotName;
        if (leftIsQuickSave != rightIsQuickSave) {
            return leftIsQuickSave;
        }
        if (left.displayName != right.displayName) {
            return left.displayName < right.displayName;
        }
        return left.summary.archivePath.string() < right.summary.archivePath.string();
    });
    return discovered;
}

} // namespace derivean::application
