#pragma once

#include <cstdint>

namespace derivean::engine::camera {

enum class OrbitalDiagnosticOverlayMode : std::uint32_t {
    NaturalSurface = 0U,
    CellArea = 1U,
    SolarIrradiance = 2U,
    SolarEnergy = 3U,
    CellVolume = 4U,
    Material = 5U,
    Density = 6U,
    SpecificInternalEnergy = 7U,
    Gravity = 8U,
    Pressure = 9U,
    EnergyDeviation = 10U,
    Temperature = 11U,
    MeltFraction = 12U,
    MantleFlow = 13U,
    MixingHeat = 14U,
    SurfaceHeight = 15U,
    ShearStrength = 16U,
    ShellThickness = 17U,
    Faults = 18U,
    Plates = 19U,
    Relief = 20U,
    Magma = 21U,
    Lava = 22U,
};

} // namespace derivean::engine::camera
