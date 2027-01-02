#pragma once

#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-relief/schema/LiveMesoElevationChannel.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <cstdint>
#include <memory>

namespace derivean::engine::stratifiedContinuum {
class StratifiedMatterVolumeTileCache;
} // namespace derivean::engine::stratifiedContinuum

namespace derivean::engine::surfaceExplorer {

struct SurfaceRelief {
    SurfaceVoxelColumn reference{};
    std::shared_ptr<const PlanetarySurfaceRelief> planetaryCells{};
    std::shared_ptr<const LocalSurfaceFlowSnapshot> localFlow{};
    std::shared_ptr<const surfaceBolides::LiveBolideCraterLedger> liveBolideCraters{};
    std::shared_ptr<const seismicMechanics::LiveSeismicLedger> liveSeismicEdits{};
    std::shared_ptr<stratifiedContinuum::StratifiedMatterVolumeTileCache> stratifiedContinuumCache{};
    std::shared_ptr<const LiveMesoElevationChannel> liveMesoElevation{};
    liveSurfaceTime::ExactLiveSurfaceTimestamp sourceTimestamp{};
    simulation::time::TimeMode sourceTimeMode = simulation::time::TimeMode::DeepTime;
    bool hasSourceTimestamp = false;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t baseRevision = 1U;
    std::uint64_t revision = 1U;
};

} // namespace derivean::engine::surfaceExplorer
