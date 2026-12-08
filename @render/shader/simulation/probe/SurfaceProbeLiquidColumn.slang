#pragma once

float computeProbeLiquidDepthMeters(SurfaceCellState cellState) {
    const float mobileDepthMeters =
        max(cellState.depthMomentumTemperature.x, 0.0) * computeMobileLiquidFraction(cellState.enthalpyAndRates.w);
    if (mobileDepthMeters == 0.0) {
        return 0.0;
    }

    // The continuum uses zero solid fraction to let granular layers flow under Coulomb friction.
    // For contact and buoyancy the grains support the player at the top of the layer.
    const uint materialIndex = min(uint(cellState.substrateAndMaterial.y + 0.5), 127u);
    const float granularCoulombRheologyModel = 2.0; // RheologyModel::GranularCoulomb
    return materialTable[materialIndex].rheologyParameters.x == granularCoulombRheologyModel ? 0.0 : mobileDepthMeters;
}

float2 computeProbeColumnVelocityMetersPerSecond(SurfaceCellState cellState) {
    const float depthMeters = cellState.depthMomentumTemperature.x;
    if (depthMeters <= 0.0) {
        return float2(0.0, 0.0);
    }

    return cellState.depthMomentumTemperature.yz / depthMeters;
}
