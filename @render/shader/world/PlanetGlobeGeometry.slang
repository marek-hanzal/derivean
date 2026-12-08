#pragma once

// GPU buffers and mesh reconstruction shared by the globe and its player marker.
struct PlanetGlobeVertex {
    float4 directionAndFlatMapLongitude;
    float flatMapLatitudeRadians;
    uint sourceTriangleFirstVertex;
    uint sourceTriangleCorner;
    uint cellIndex;
};

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget;
    float4 doubleSingleLow;
    float4 interiorThermalState;
    float4 interiorEnergyLedger;
};

// Exact closed-form integer barycentric subdivision for arbitrary N >= 1 (N * N CCW sub-triangles per Delaunay triangle).
// Shared triangle edges evaluate identical integer ratios (iu/N, iv/N, iw/N) on both incident triangles (zero cracks, #107, #108).
void decodeBarycentricSubdivisionVertex(
    uint subVertexIndex,
    uint subdivN,
    out uint iuOut,
    out uint ivOut
) {
    if (subdivN <= 1u) {
        iuOut = (subVertexIndex == 1u) ? 1u : 0u;
        ivOut = (subVertexIndex == 2u) ? 1u : 0u;
        return;
    }
    const uint subTriIdx = subVertexIndex / 3u;
    const uint corner = subVertexIndex - subTriIdx * 3u;
    const uint totalSubTris = subdivN * subdivN;
    const uint rev = (totalSubTris - 1u) - min(subTriIdx, totalSubTris - 1u);
    uint k = uint(floor(sqrt(float(rev) + 0.25)));
    if ((k + 1u) * (k + 1u) <= rev) {
        k += 1u;
    }
    if (k * k > rev) {
        k -= 1u;
    }
    const uint row = (subdivN - 1u) - k;
    const uint rowStart = row * (2u * subdivN - row);
    const uint offsetInRow = subTriIdx - rowStart;
    const uint col = offsetInRow >> 1u;
    const bool isInverted = (offsetInRow & 1u) != 0u;
    if (!isInverted) {
        // Upward CCW sub-triangle: (col, row), (col + 1, row), (col, row + 1)
        iuOut = col + ((corner == 1u) ? 1u : 0u);
        ivOut = row + ((corner == 2u) ? 1u : 0u);
    } else {
        // Inverted CCW sub-triangle: (col + 1, row), (col + 1, row + 1), (col, row + 1)
        iuOut = col + ((corner == 2u) ? 0u : 1u);
        ivOut = row + ((corner == 0u) ? 0u : 1u);
    }
}

float computePlanetGlobeElevationOffsetMeters(PlanetCellState cell, float referenceFluidDepthMeters) {
    return cell.substrateAndMaterial.x + max(cell.depthAndMomentum.x, 1.0e-3) - referenceFluidDepthMeters;
}

static const float minimumOrbitalGlobeRelief = -0.22;
static const float maximumOrbitalGlobeRelief = 0.30;

float3 computeOrbitalGlobePosition(
    float3 direction,
    float elevationOffsetMeters,
    float baseRadius,
    float reliefScale
) {
    return direction * (baseRadius + clamp(elevationOffsetMeters * reliefScale, minimumOrbitalGlobeRelief, maximumOrbitalGlobeRelief));
}
