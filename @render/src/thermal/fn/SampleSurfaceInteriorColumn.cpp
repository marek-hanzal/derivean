#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

SurfaceAnchorInteriorColumn sampleAuthoritativeHostInteriorColumn(
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& anchor
) noexcept {
    // Sample the same continuous barycentric planetary field used for surface temperature/enthalpy
    // so crossing an SCVT Voronoi boundary never creates a discontinuous geothermal cliff (#93).
    const auto continuousSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        anchor.anchorDirection
    );
    const double columnDepthMeters = std::max(continuousSample.fluidDepthMeters, 0.0);
    // Pack the conserved readback quantity directly to preserve the sampled column energy.
    const double depthEnthalpy = columnDepthMeters > 0.0 ? continuousSample.columnEnthalpyEquivalentKelvinMeters : 0.0;
    const float depthEnthalpyHigh = static_cast<float>(depthEnthalpy);
    const float depthEnthalpyLow = static_cast<float>(depthEnthalpy - static_cast<double>(depthEnthalpyHigh));
    const float mantleDeltaHigh = static_cast<float>(continuousSample.mantleTemperatureDeltaKelvin);
    const float mantleDeltaLow =
        static_cast<float>(continuousSample.mantleTemperatureDeltaKelvin - static_cast<double>(mantleDeltaHigh));

    const auto primaryMaterial = worldState.currentPlanetState.primaryFluidMaterial;
    const auto equilibrium = derivean::simulation::material::equilibratePhaseFromEnthalpy(
        continuousSample.specificEnthalpyEquivalentKelvin,
        primaryMaterial
    );
    const float thermoSlot =
        static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(primaryMaterial));
    const float currentSlot =
        static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(equilibrium.effectiveMaterialIdentifier));

    return SurfaceAnchorInteriorColumn{
        depthEnthalpyHigh,
        depthEnthalpyLow,
        static_cast<float>(columnDepthMeters),
        thermoSlot,
        mantleDeltaHigh,
        mantleDeltaLow,
        static_cast<float>(continuousSample.crustThicknessMeters),
        currentSlot,
    };
}

} // namespace derivean::render::simulation
