#pragma once

#include "chemistry/schema/ElementMasses.hpp"

#include <optional>

namespace derivean::simulation::rheology {

enum class EquantCrystalSurface { Smooth, Rough };
enum class CrystalAssemblage { Unresolved, BridgmaniteFerropericlase };

// Simple shear in a representative volume. Both fractions use the whole volume.
// Unknown shear is distinct from a measured zero. The bubble radius is the maximum.
struct SilicateLoad {
    double pressurePascals = 0.;
    double temperatureKelvin = 0.;
    double crystalVolumeFraction = 0.;
    double bubbleVolumeFraction = 0.;
    chemistry::ElementMasses liquidElements{};
    std::optional<double> shearRatePerSecond{};
    std::optional<double> grainDiameterMeters{};
    std::optional<double> bubbleRadiusMeters{};
    std::optional<double> surfaceTensionNewtonsPerMeter{};
    EquantCrystalSurface crystalSurface = EquantCrystalSurface::Smooth;
    CrystalAssemblage crystalAssemblage = CrystalAssemblage::Unresolved;
};

} // namespace derivean::simulation::rheology
