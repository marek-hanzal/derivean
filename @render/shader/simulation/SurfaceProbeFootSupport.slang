#pragma once

struct FootSurfaceSupport {
    SurfaceCellState centerColumn;
    float centerHeightMeters;
    float2 heightAndRate;
    float4 directionalHeightsMeters;
};

float2 selectHigherFootSupport(float2 currentSupport, float2 candidateSupport) {
    // At a height tie the faster rising sample determines the forward rate of the maximum.
    return candidateSupport.x > currentSupport.x ||
        (candidateSupport.x == currentSupport.x && candidateSupport.y > currentSupport.y)
        ? candidateSupport
        : currentSupport;
}

FootSurfaceSupport evaluateFootSurfaceSupport(float2 positionMeters) {
    const float coreRadiusMeters = 0.12;
    const float capsuleRadiusMeters = 0.32;
    const float capsuleDiagonalMeters = 0.226274;
    const float solidPerimeterStepLimitMeters = 0.28;
    const float2 coreOffsetsMeters[4] = {
        float2(coreRadiusMeters, 0.0), float2(-coreRadiusMeters, 0.0),
        float2(0.0, coreRadiusMeters), float2(0.0, -coreRadiusMeters),
    };
    const float2 perimeterOffsetsMeters[8] = {
        float2(capsuleDiagonalMeters, capsuleDiagonalMeters),
        float2(capsuleDiagonalMeters, -capsuleDiagonalMeters),
        float2(-capsuleDiagonalMeters, capsuleDiagonalMeters),
        float2(-capsuleDiagonalMeters, -capsuleDiagonalMeters),
        float2(capsuleRadiusMeters, 0.0), float2(-capsuleRadiusMeters, 0.0),
        float2(0.0, capsuleRadiusMeters), float2(0.0, -capsuleRadiusMeters),
    };

    FootSurfaceSupport result = (FootSurfaceSupport)0;
    result.heightAndRate = evaluateCurvedSurfaceDynamics(positionMeters, result.centerColumn);
    result.centerHeightMeters = result.heightAndRate.x;
    SurfaceCellState sampledColumn;
    [unroll]
    for (uint sampleIndex = 0u; sampleIndex < 4u; ++sampleIndex) {
        const float2 dynamics = evaluateCurvedSurfaceDynamics(positionMeters + coreOffsetsMeters[sampleIndex], sampledColumn);
        result.heightAndRate = selectHigherFootSupport(result.heightAndRate, dynamics);
    }

    const float coreHeightMeters = result.heightAndRate.x;
    float perimeterHeightsMeters[8];
    // Tall solid cliffs stay in the horizontal collision queries. Mobile waves and climbable
    // perimeter steps can provide vertical support and carry their own surface rate.
    [unroll]
    for (uint sampleIndex = 0u; sampleIndex < 8u; ++sampleIndex) {
        const float2 dynamics = evaluateCurvedSurfaceDynamics(
            positionMeters + perimeterOffsetsMeters[sampleIndex], sampledColumn
        );
        perimeterHeightsMeters[sampleIndex] = dynamics.x;
        if (dynamics.x <= coreHeightMeters + solidPerimeterStepLimitMeters ||
            computeProbeLiquidDepthMeters(sampledColumn) > 0.05) {
            result.heightAndRate = selectHigherFootSupport(result.heightAndRate, dynamics);
        }
    }

    result.directionalHeightsMeters = max(
        float4(perimeterHeightsMeters[4], perimeterHeightsMeters[5], perimeterHeightsMeters[6], perimeterHeightsMeters[7]),
        max(
            float4(perimeterHeightsMeters[0], perimeterHeightsMeters[2], perimeterHeightsMeters[0], perimeterHeightsMeters[1]),
            float4(perimeterHeightsMeters[1], perimeterHeightsMeters[3], perimeterHeightsMeters[2], perimeterHeightsMeters[3])
        )
    );
    return result;
}
