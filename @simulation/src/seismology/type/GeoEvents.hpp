#pragma once

#include "geometry/type/Vec3.hpp"
#include "grid/type/GridTags.hpp"

#include <cstdint>

namespace derivean::seismology {

enum class GeoEventKind : uint8_t {
    Earthquake = 0, // Subduction megathrust or active tectonic fault rupture
    Eruption = 1,   // Volcanic arc / rift explosive ash & tephra eruption
};

// Active tectonic fault or volcanic vent extracted deterministically from planet::Planet geology.
struct GeoSite {
    geometry::Vec3 unitDir;
    int32_t cell{};
    GeoEventKind kind{GeoEventKind::Earthquake};
    bool submarine{};        // strictly ocean-covered
    double activity{};       // normalized [0..1] tectonic/magmatic recurrence weight
    bool thrust{};           // compressive fault proxy, see docs/credits/planet.md
    double ventElevationM{}; // crater floor above spherical datum
    bool silicic{};
    double chamberM3{};
    double magmaSupplyM3S{};
    double chamberBirthSeconds{};
    double silicaMassFraction{};

    [[nodiscard]] grid::CellId<grid::TectonicTag> cellId() const noexcept {
        return grid::CellId<grid::TectonicTag>{cell};
    }
    bool operator==(const GeoSite&) const = default;
};

// Deterministic live seismic rupture or volcanic eruption active at a given calendar instant.
struct GeoEvent {
    uint64_t id{};         // unique deterministic ID (kind + site cell + cadence window)
    GeoEventKind kind{GeoEventKind::Earthquake};
    geometry::Vec3 unitDir; // epicenter / vent unit direction on S²
    double startSeconds{}; // calendar time when event began (s)
    double durationSec{};  // active duration (s)
    double magnitude{};    // Moment magnitude Mw (5.5..9.0) for Earthquake; VEI (2..6) for Eruption
    double energyJoules{}; // seismic radiation for quake, opening pressure/kinetic release for eruption
    double openingDurationSec{};
    double releasedVolumeM3{};
    double eruptionRateKgS{}; // dense-rock mass crossing the conduit (kg/s)
    double ventElevationM{};
    double ventTemperatureK{};
    double ashRateKgS{};   // airborne fraction of the erupting mass (kg/s)
    double heatWatts{};    // sensible heat transferred to the atmosphere
    double vapourKgS{};    // eruptive water vapour (kg/s)
    bool submarine{};      // strictly ocean-covered
    int32_t cell{-1};
    bool tsunamiSource{};  // submerged convergent fault with significant vertical slip proxy
    bool silicic{};
    double silicaMassFraction{};

    [[nodiscard]] grid::CellId<grid::TectonicTag> cellId() const noexcept {
        return grid::CellId<grid::TectonicTag>{cell};
    }
    bool operator==(const GeoEvent&) const = default;
};

// Local summary of globally active earthquakes and volcanic eruptions relative to an observer on S².
struct GeoEventSummary {
    int activeQuakes{};
    int activeEruptions{};
    double nearestQuakeKm{1e9};
    double nearestQuakeMw{};
    double nearestEruptionKm{1e9};
    double nearestEruptionVei{};
};

// Local seismic ground-motion estimate from Joyner & Boore (1981) GMPE attenuation.
struct SeismicShaking {
    double pgaG{};         // peak ground acceleration in units of g (0 when calm)
    double intensity01{};  // normalized [0..1] perceptual shake amplitude
    double nearestMw{};    // magnitude of dominant felt earthquake
    double nearestKm{1e9}; // epicentral distance (km)
    uint64_t eventId{};    // dominant felt earthquake ID (0 when calm)
};

// Authoritative seismic shear-wave arrival and felt-domain eligibility relative to an observer on S².
struct SeismicArrival {
    double angularDistRad{};         // great-circle angular separation from observer [0, pi] (rad)
    double distanceKm{};             // great-circle epicentral distance (km)
    double travelSeconds{};          // S-wave propagation time distanceKm / SeismicShearWaveKmS (s)
    double etaSeconds{};             // remaining seconds until arrival (0 when arrived or !eligible)
    double elapsedSinceArrivalSec{}; // calendarSeconds - (startSeconds + travelSeconds) when arrived
    bool eligible{};                 // true when within SeismicMaxFeltDistKm and wave arrives within active lifetime
    bool arrived{};                  // true when eligible and wave has reached the observer within active lifetime
};

} // namespace derivean::seismology
