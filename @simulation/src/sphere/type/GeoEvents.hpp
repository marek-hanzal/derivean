#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::sim {

enum class GeoEventKind : uint8_t {
    Earthquake = 0, // Subduction megathrust or active tectonic fault rupture
    Eruption = 1,   // Volcanic arc / rift explosive ash & tephra eruption
};

// Active tectonic fault or volcanic vent extracted deterministically from SpherePlanet geology.
struct GeoSite {
    geometry::Vec3 unitDir;
    int32_t cell{};
    GeoEventKind kind{GeoEventKind::Earthquake};
    bool submarine{};  // strictly ocean-covered
    double activity{}; // normalized [0..1] tectonic/magmatic recurrence weight
    bool thrust{};     // compressive fault proxy, see docs/credits/planet.md
    double ventElevationM{}; // crater floor above spherical datum
    bool silicic{};
    double chamberM3{};
    double magmaSupplyM3S{};
    double chamberBirthSeconds{};
    double silicaMassFraction{};
};

// Deterministic live seismic rupture or volcanic eruption active at a given calendar instant.
struct GeoEvent {
    uint64_t id{};         // unique deterministic ID (kind + site cell + cadence window)
    GeoEventKind kind{GeoEventKind::Earthquake};
    geometry::Vec3 unitDir;          // epicenter / vent unit direction on S²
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
    double pgaG{};          // peak ground acceleration in units of g (0 when calm)
    double intensity01{};   // normalized [0..1] perceptual shake amplitude
    double nearestMw{};     // magnitude of dominant felt earthquake
    double nearestKm{1e9};  // epicentral distance (km)
    uint64_t eventId{};     // dominant felt earthquake ID (0 when calm)
};

// Source and developing cloud dimensions of an explosive volcanic eruption.
struct PlinianColumn {
    double heightM{};         // column top height above vent (m)
    double umbrellaRadiusM{}; // spreading umbrella anvil radius (m)
    double ventRadiusM{};     // gas-thrust stem radius at vent base (m)
    double neutralHeightM{};  // umbrella plane relative to the vent
    double umbrellaThicknessM{};
    double umbrellaOpticalDepth{};
    double ashAloftKg{};      // mass retained in the young umbrella before it is sheared away
    double heatWatts{};
    double ventTemperatureK{};
    geometry::Vec3 wind;                // ECEF tangent air velocity at the umbrella height (m/s)
    geometry::Vec3 umbrellaCentre;      // unit direction; wind bends the rising column toward it
    double feedFraction{};    // transient optical weight of the remaining column after cutoff
    double riseBaseM{};       // bottom of the detached stem above the stopped vent
};

} // namespace derivean::sim
