#pragma once

#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace derivean::engine::planetPersistence {

inline constexpr std::array<char, 8> planetArchiveFormatMagic{'D', 'R', 'V', 'P', 'L', 'N', 'T', '\0'};
inline constexpr std::array<char, 8> planetArchiveFooterMagic{'D', 'R', 'V', 'E', 'N', 'D', '0', '1'};
inline constexpr std::uint32_t planetArchiveFormatVersion = 1U;

inline constexpr std::array<char, 8> playerSessionFormatMagic{'D', 'R', 'V', 'S', 'E', 'S', 'S', '\0'};
inline constexpr std::uint32_t playerSessionFormatVersion = 2U;

inline constexpr std::uint64_t defaultCheckpointIntervalMegayears = 250U;
inline constexpr std::uint64_t yearsPerMegayear = 1'000'000U;

inline constexpr int defaultArchiveCompressionLevel = 3;
inline constexpr int minimumArchiveCompressionLevel = 1;
inline constexpr int maximumArchiveCompressionLevel = 19;

inline constexpr std::size_t planetArchiveHeaderByteSize = 256U;
inline constexpr std::size_t planetArchiveCheckpointIndexEntryByteSize = 64U;
inline constexpr std::size_t planetArchiveFooterByteSize = 32U;

inline constexpr std::uint32_t maximumArchiveCheckpointCount = 100'000U;
inline constexpr std::uint64_t maximumUncompressedCheckpointByteSize = 512ULL * 1024ULL * 1024ULL;
inline constexpr std::uint64_t maximumCompressedCheckpointByteSize = 512ULL * 1024ULL * 1024ULL;
inline constexpr std::uint64_t maximumPlayerSessionByteSize = 64ULL * 1024ULL * 1024ULL;
inline constexpr std::uint64_t maximumPlayerSessionEditDeltaCount = 1'000'000U;

inline constexpr std::uint64_t checkpointEntryFlagFinalState = 1ULL << 0U;
inline constexpr std::uint64_t checkpointEntryFlagDayTimeMode = 1ULL << 1U;

inline constexpr std::string_view planetArchiveFileExtension = ".drvplanet";
inline constexpr std::string_view playerSessionFileExtension = ".drvsession";
inline constexpr std::string_view defaultPlanetStorageSlotName = "quicksave";
inline constexpr stringIdentifier::StringIdentifier defaultPlanetStorageSlotIdentifier =
    stringIdentifier::makeCompileTimeStringIdentifier(defaultPlanetStorageSlotName);

} // namespace derivean::engine::planetPersistence
