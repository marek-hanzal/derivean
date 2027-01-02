#pragma once

#include "astronomy/schema/PlanetEarthshineState.hpp"
#include "planet/schema/PlanetFrame.hpp"

#include <cstdint>
#include <memory>
#include <optional>

namespace derivean::application {

struct PlanetPresentationState {
    std::shared_ptr<const PlanetFrame> prepared;
    std::shared_ptr<const PlanetFrame> submitted;
    std::shared_ptr<const engine::planetRun::Snapshot> cachedSelectionSnapshot;
    std::optional<engine::planetView::Selection> cachedSelection;
    std::optional<engine::planetView::Reading> cachedSelectionReading;
    bool cachedSelectionUsedFullRelief = false;
    bool cachedSelectionHadLiveFlow = false;
    std::uint64_t cachedSelectionLiveReliefRevision = 0U;
    std::uint64_t cachedMeanSurfaceTemperatureRunIdentity = 0U;
    std::uint64_t cachedMeanSurfaceTemperatureSnapshotRevision = 0U;
    double cachedMeanSurfaceTemperatureKelvin = 288.0;
    bool hasCachedMeanSurfaceTemperature = false;
    std::uint64_t cachedAtmosphereRunIdentity = 0U;
    std::uint64_t cachedAtmosphereSnapshotRevision = 0U;
    bool hasCachedAtmosphereState = false;
    render::world::PlanetAtmosphericRenderingState cachedAtmosphereState{};
    std::uint64_t cachedEarthshineRunIdentity = 0U;
    std::uint64_t cachedEarthshineSnapshotRevision = 0U;
    std::uint64_t cachedEarthshineMapRevision = 0U;
    std::uint64_t cachedEarthshineMapPublicationSerial = 0U;
    bool cachedEarthshineHasSurfaceMap = false;
    bool hasCachedEarthshineState = false;
    simulation::astronomy::PlanetEarthshineState cachedEarthshineState{};
    bool planetVisible = false;
    std::uint64_t submittedFrameNumber = 0U;
};

} // namespace derivean::application
