#pragma once

#include "lighthouse/LighthouseStepObserver.hpp"

#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::test {

struct LighthouseProfileConfiguration {
    std::string profileName;
    std::uint32_t mantleSubdivisionLevel = 3U;
    std::uint32_t durationMillionYears = 200U;
    double stepDurationMillionYears = 1.0;
    std::vector<std::uint64_t> defaultSeeds{42ULL, 7ULL, 137ULL};
    std::vector<std::uint32_t> milestoneAgesMillionYears{50U, 100U, 150U, 200U};
};

struct LighthouseManifestData {
    std::string revision;
    std::vector<std::uint64_t> seeds;
    std::uint32_t durationMillionYears = 0U;
    std::uint32_t mantleSubdivisionLevel = 3U;
    std::uint32_t surfaceSubdivisionLevel = 5U;
    double stepDurationMillionYears = 1.0;
    std::uint32_t surfaceCellCount = 0U;
    std::string gridSha256Hexadecimal;
    std::string fixtureName = "evolveSeed42RealPlanet-default-v1";
};

// Matches an elapsed physical age [Myr] against an explicit integer milestone schedule without snapping off-grid steps.
[[nodiscard]] std::optional<std::uint32_t> matchLighthouseMilestoneAge(
    double elapsedAgeMillionYears, std::span<const std::uint32_t> milestoneAgesMillionYears) noexcept;

// Passive RAII exporter for one planet seed run (grid0.bin, milestone fields<age>.bin, and step-by-step data.log).
class LighthouseSeedRunExporter final : public LighthouseStepObserver {
  public:
    LighthouseSeedRunExporter(std::filesystem::path seedOutputDirectory,
                              std::vector<std::uint32_t> milestoneAgesMillionYears);
    ~LighthouseSeedRunExporter() override;

    LighthouseSeedRunExporter(const LighthouseSeedRunExporter&) = delete;
    LighthouseSeedRunExporter& operator=(const LighthouseSeedRunExporter&) = delete;
    LighthouseSeedRunExporter(LighthouseSeedRunExporter&&) = delete;
    LighthouseSeedRunExporter& operator=(LighthouseSeedRunExporter&&) = delete;

    [[nodiscard]] bool observeStep(const LighthouseStepObservation& observation) override;
    [[nodiscard]] bool finalize(bool evolutionSucceeded, int failureCount);

    [[nodiscard]] std::optional<std::uint64_t> observedPlanetSeed() const noexcept {
        return observedPlanetSeed_;
    }

    [[nodiscard]] std::uint32_t observedSurfaceSubdivisionLevel() const noexcept {
        return observedSurfaceSubdivisionLevel_;
    }

    [[nodiscard]] std::uint32_t observedSurfaceCellCount() const noexcept {
        return observedSurfaceCellCount_;
    }

    [[nodiscard]] std::uint32_t observedStepCount() const noexcept {
        return observedStepCount_;
    }

    [[nodiscard]] const std::string& gridSha256Hexadecimal() const noexcept {
        return gridSha256Hexadecimal_;
    }

    [[nodiscard]] const std::vector<std::uint32_t>& exportedMilestoneAges() const noexcept {
        return exportedMilestoneAges_;
    }

  private:
    [[nodiscard]] bool ensureLogFileOpened();
    [[nodiscard]] bool writeGridBinaryFile(const LighthouseStepObservation& observation);
    [[nodiscard]] bool writeSnapshotFieldsBinaryFile(const LighthouseStepObservation& observation,
                                                     std::uint32_t milestoneAgeMillionYears) const;

    std::filesystem::path seedOutputDirectory_;
    std::vector<std::uint32_t> milestoneAgesMillionYears_;
    std::FILE* logFileHandle_ = nullptr;
    bool finalized_ = false;
    std::optional<std::uint64_t> observedPlanetSeed_{};
    std::uint32_t observedSurfaceSubdivisionLevel_ = 0U;
    std::uint32_t observedSurfaceCellCount_ = 0U;
    std::uint32_t observedStepCount_ = 0U;
    std::string gridSha256Hexadecimal_;
    std::vector<std::uint32_t> exportedMilestoneAges_;
};

[[nodiscard]] std::string resolveLighthouseGitRevision();
[[nodiscard]] bool writeLighthouseRunManifestJson(const std::filesystem::path& outputRootDirectory,
                                                  const LighthouseManifestData& manifestData);
[[nodiscard]] int runLighthouseProfileExport(const LighthouseProfileConfiguration& profileConfiguration);

} // namespace derivean::simulation::test
