#pragma once

#include "crustal-tectonics/fn/ClassifyAndersonFault.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "crustal-tectonics/schema/TectonicColumnDiagnostics.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalTectonics {

struct LithosphericStressField {
    std::vector<TectonicColumnDiagnostics> columns;
    std::vector<core::Vector3Double> basalVelocitiesMetersPerSecond;
    std::vector<double> unconstrainedViscousStressPascals;
    std::vector<double> surfaceFluidMobilityFactors;
    std::vector<double> surfaceCohesionPascals;
    std::vector<double> conductiveCrustThicknessesMeters;
    std::vector<double> peakLithosphericStrengthsPascals;
    std::vector<double> surfaceSkinTemperaturesKelvin;
    std::vector<double> upperMantleViscositiesPascalSeconds;
    std::vector<double> intactYieldStressPascals;
    std::vector<double> lithosphereCreepViscositiesPascalSeconds;
    std::vector<double> basalShearThicknessesMeters;
    std::vector<double> accumulatedPlasticStrains;
    std::uint32_t activeFaultColumnCount = 0U;
    std::uint32_t activeThrustFaultColumnCount = 0U;
    std::uint32_t activeNormalFaultColumnCount = 0U;
    std::uint32_t activeStrikeSlipFaultColumnCount = 0U;
};

// Reconstructs upper-mantle (layer K-2) tangent velocities via Perot (2000) Voronoi duality, computes the
// discrete 2D lithospheric strain-rate tensor, deviatoric stress, strain-weakened Byerlee yield stress,
// and Anderson faults.
[[nodiscard]] std::expected<LithosphericStressField, std::string> evaluateLithosphericStress(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond,
    std::span<const double> cellCreepingViscositiesPascalSeconds,
    std::span<const double> columnConvectiveHeatFluxWattsPerSquareMeter,
    const CrustalTectonicsConfiguration& configuration,
    const PlanetaryMorphologyMemory* priorMorphologyMemory = nullptr, core::WorkQueue* workQueue = nullptr,
    std::span<const double> columnRadiatingSurfaceTemperaturesKelvin = {});

} // namespace derivean::simulation::crustalTectonics
