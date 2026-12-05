#pragma once

#include "astronomy/type/Instant.hpp"
#include "astronomy/type/Sky.hpp"
#include "impacts/type/Impacts.hpp"
#include "planet/type/Planet.hpp"
#include "planet/type/WorldSnapshot.hpp"
#include "seismology/type/GeoEvents.hpp"
#include "tsunami/type/Tsunami.hpp"
#include "volcanism/type/VolcanicFlow.hpp"
#include "weather/type/SpectralAir.hpp"

#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::geomorphology {
struct CascadeSampleProvider;
} // namespace derivean::geomorphology

namespace derivean::planet {

// Baseline live-volcanic inventory captured when staging a geological step so eruptions
// arriving while pre-commit weather catches up trigger an exact re-stage from post-eruption state.
struct StagedVolcanicBaseline {
    double liveVolcanicFelsic{};
    double liveVolcanicBasalt{};
    double interiorFelsic{};
    double interiorBasalt{};
    double magmaticWater{};
    double co2Bar{};
    std::shared_ptr<const volcanism::VolcanicDepositSnapshot> volcanicDeposits;
    uint64_t volcanicDepositRevision{};
};

// Persisted staged geological commit held across maxAirSteps-limited frames so pre-commit weather
// catches up to the exact discovered commit boundary without discarding or re-running geology.
struct StagedGeologyCommit {
    double originSeconds{};
    double nominalStepYears{};
    double committedDtYears{};
    double actualCommitSeconds{};
    bool surfacePublished{};
    StagedVolcanicBaseline volcanicBase;
    Planet stagedPlanet;
    StagedSnapshotBlocks stagedBlocks;
};

// Unified planetary world state: icosahedral dual Voronoi planet + pure spectral Y_lm atmosphere
// + S^2 astronomical Earth-Sun-Moon geometry + live seismic/volcanic geodynamics.
struct World {
    Planet planet;
    weather::SpectralAir air;
    astronomy::Instant instant;
    astronomy::Sky sky;
    std::vector<seismology::GeoSite> geoSites;
    std::vector<seismology::GeoEvent> activeEvents;
    std::vector<impacts::ImpactEvent> activeImpacts;
    std::vector<seismology::GeoEvent> visibleEruptions; // active columns and their short post-cutoff tails
    volcanism::VolcanicFlowState volcanicFlows;
    tsunami::TsunamiState tsunamis;

    // Causal clock & immutable snapshot cache state.
    bool geologyOriginInitialized{false};   // true once geologyOriginSeconds is anchored to instant/pendingYears
    double geologyOriginSeconds{};          // calendar second where planet.time has pendingYears == 0
    double geologySyncedPendingYears{};     // last planet.pendingYears synced with geologyOriginSeconds
    double previousGeologyTimeYears{};      // prior committed geological age for FieldValidityInterval
    GeologyStepStatus lastGeologyStatus{};  // outcome of most recent live geological step attempt
    bool geologyHalted{false};              // latched true after permanent live geology failure; cleared on reset/new world
    GeologyFailureReason geologyHaltReason{GeologyFailureReason::None};
    uint64_t geologyRevision{1};            // monotonically incremented on geology commits (invalidates volcanic ground cache)
    uint64_t snapshotRevision{1};           // monotonically incremented on geology commit or contract republication
    uint64_t cachedSnapshotRevision{0};
    bool volcanicMaterialDirty{false};      // true while deferred volcanic flow batches await a single material block refresh
    std::shared_ptr<const MaterialMemoryBlock> cachedMaterialMemory;
    std::shared_ptr<const StructuralMemoryBlock> cachedStructuralMemory;
    std::shared_ptr<const ProcessMemoryBlock> cachedProcessMemory;
    std::shared_ptr<const ProcessMemoryBlock> cachedIntervalMeanProcessMemory;
    std::shared_ptr<const std::vector<RiverCrossingContract>> cachedRiverCrossings;
    std::shared_ptr<const std::vector<RiverCrossingContract>> cachedIntervalMeanRiverCrossings;
    std::optional<StagedGeologyCommit> stagedGeology;
    // Optional live cubed-sphere cascade provider attached when landed (`nullptr` in Deep-Time / terra / tests).
    std::shared_ptr<const geomorphology::CascadeSampleProvider> cascade;
};

} // namespace derivean::planet
