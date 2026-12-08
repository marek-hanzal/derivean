#include "horizon/fn/ComputePlanetarySurfaceReliefEnvelope.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "horizon/type/SurfaceReliefEnvelope.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::world {

SurfaceReliefEnvelope computePlanetarySurfaceReliefEnvelope(const SimulationWorldState& worldState) noexcept {
    const auto& config = worldState.planetConfiguration;
    const auto& interior = config.interiorConfiguration;
    const double planetRadius = std::max(config.planetRadiusMeters, 1.0);

    // Bedrock elevation is clamped to [-maxRelief, +maxRelief] in InteriorThermalCommon.slang;
    // also include the Airy chemical-crust buoyancy upper bound for custom crust configurations.
    const double isostaticReliefBound = std::max(interior.maximumIsostaticReliefMeters, 100.0);
    const double mantleDensity = std::max(interior.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter, 1000.0);
    const double felsicDensity = std::clamp(
        interior.felsicCrustReferenceDensityKilogramsPerCubicMeter,
        100.0,
        mantleDensity
    );
    const double airyCrustBuoyancyBound =
        std::max(0.0, interior.maximumChemicalCrustThicknessMeters) * ((mantleDensity - felsicDensity) / mantleDensity);
    const double bedrockHalfRangeMeters = std::max(isostaticReliefBound, airyCrustBuoyancyBound);

    // Surface elevation offset is (bedrock + fluidDepth) - referenceFluidDepthMeters.
    // Account for dry columns (-refDepth), basin fluid pooling / wave crests (+max(refDepth, 4 * waveAmp)),
    // and D3's local Airy reference depth wave headroom (256 m).
    const double referenceFluidDepthMeters = std::max(config.referenceFluidDepthMeters, 0.0);
    const double fluidMaxExcessMeters = std::max(
        referenceFluidDepthMeters,
        4.0 * std::abs(config.initialWaveAmplitudeMeters)
    );
    const double localDomainHeadroomMeters = static_cast<double>(gpu::gpuSurfaceDomainReferenceDepthMeters[3U]);

    double minElevationMeters = -(bedrockHalfRangeMeters + referenceFluidDepthMeters + localDomainHeadroomMeters);
    double maxElevationMeters = bedrockHalfRangeMeters + fluidMaxExcessMeters + localDomainHeadroomMeters;

    const auto& diag = worldState.latestPlanetDiagnostics;
    if (diag.maximumDepthMeters > 0.0 ||
        diag.maximumBedrockElevationMeters != 0.0 ||
        diag.minimumBedrockElevationMeters != 0.0) {
        const double observedMax =
            diag.maximumBedrockElevationMeters +
            std::max(diag.maximumDepthMeters - referenceFluidDepthMeters, 0.0) +
            localDomainHeadroomMeters;
        const double observedMin =
            diag.minimumBedrockElevationMeters +
            std::min(diag.minimumDepthMeters - referenceFluidDepthMeters, 0.0) -
            localDomainHeadroomMeters;
        maxElevationMeters = std::max(maxElevationMeters, observedMax);
        minElevationMeters = std::min(minElevationMeters, observedMin);
    }

    // Keep inner envelope sphere radius R_min = planetRadius + minElevationMeters >= 1.0 m.
    minElevationMeters = std::max(minElevationMeters, -(planetRadius - 1.0));
    return SurfaceReliefEnvelope{minElevationMeters, maxElevationMeters};
}

} // namespace derivean::engine::world
