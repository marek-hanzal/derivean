#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "history/service/PagedHistoryChannel.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

inline constexpr std::uint32_t maximumCellImpactHistoryKnotCount = 8U;

// Monotonic arrival-fluence cohort knot recording cumulative burial and unclamped degradation optical depth at a
// host cell so newly arriving synthetic craters retain fresh physical depth even after old crust saturates (K1).
struct CellImpactHistoryKnot {
    float fluencePerSquareKilometer = 0.0F;
    float cumulativeBurialDepthMeters = 0.0F;
    float cumulativeDegradationOpticalDepth = 0.0F;

    bool operator==(const CellImpactHistoryKnot&) const = default;
};

struct CellImpactHistoryTrack {
    std::array<CellImpactHistoryKnot, maximumCellImpactHistoryKnotCount> knots{};
    std::uint8_t knotCount = 0U;

    bool operator==(const CellImpactHistoryTrack&) const = default;
};

// Authoritative planetary impact crater state persisted losslessly across Deep-Time steps.
// Stores sub-resolution explicit macro craters in a pointer-stable paged history channel, permanently baked
// L_surface flexural impact relief, material-bound Lagrangian crust origins and surface remelt generations,
// monotonic arrival-fluence cohort history tracks (burial + unclamped degradation), and cumulative bolide accounting.
struct ImpactCraterCatalog {
    std::uint64_t bombardmentSeed = 0U;
    double elapsedBombardmentSeconds = 0.0;
    std::int64_t elapsedBombardmentWholeSeconds = 0;
    double elapsedBombardmentFractionalSeconds = 0.0;
    std::uint64_t completedStepCount = 0U;
    double referenceGravityMetersPerSecondSquared = 9.81;

    // Cumulative physical bolide mass, kinetic energy, impact melt, and count ledger across planetary history.
    std::uint64_t cumulativeBolideCount = 0U;
    double cumulativeImpactorAccretedMassKilograms = 0.0;
    double cumulativeImpactorDeliveredKineticEnergyJoules = 0.0;
    double cumulativeImpactMeltVolumeCubicMeters = 0.0;

    history::PagedHistoryChannel<ImpactCraterRecord> macroCraters;
    // Append-only immutable birth descriptions for retained macro craters, permanently indexed by
    // HistoryEventRecord::payloadChannelIndex. Never compacted or reordered as macroCraters evolves.
    history::PagedHistoryChannel<ImpactCraterRecord> craterBirthRecords;
    std::vector<float> cellImpactFluencePerSquareKilometer;
    std::vector<float> cellImpactBurialDepthMeters;
    std::vector<float> cellImpactBurialFluenceFloor;
    std::vector<float> cellImpactBurialFluenceCeiling;
    std::vector<float> cellImpactDegradation;
    std::vector<CellImpactHistoryTrack> cellImpactHistoryTracks;
    // Per-band transmitted fluence [N(>=1 km)/km^2 equivalent] and arrival-fluence cohort history tracks encoding
    // per-band atmospheric entry screening, band-radius-scaled aeolian abrasion (~R_band^-2), and Solomon-Comer-Head
    // viscoelastic relaxation. cellMesoscaleBandReferenceFluencePerSquareKilometer mirrors
    // cellImpactFluencePerSquareKilometer so manual scalar fluence overrides automatically fall back without staleness.
    std::vector<std::array<float, mesoscaleBandCount>> cellMesoscaleBandFluencePerSquareKilometer;
    std::vector<float> cellMesoscaleBandReferenceFluencePerSquareKilometer;
    std::vector<std::array<CellImpactHistoryTrack, mesoscaleBandCount>> cellMesoscaleBandHistoryTracks;
    std::vector<float> cellBakedImpactReliefMeters;
    // Parity-encoded remelt generation: even = active solid crust generation, odd = currently super-solidus molten.
    std::vector<std::uint32_t> cellSurfaceGenerationId;
    // Advected Lagrangian unit direction where each cell's solid crustal patch originated (re-seeded on remelt).
    std::vector<float> cellMaterialOriginX;
    std::vector<float> cellMaterialOriginY;
    std::vector<float> cellMaterialOriginZ;

    bool operator==(const ImpactCraterCatalog&) const = default;
};

} // namespace derivean::simulation::crustalImpacts
