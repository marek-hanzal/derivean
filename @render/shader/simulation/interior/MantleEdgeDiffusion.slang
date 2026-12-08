#pragma once

// Conservative two-point finite-volume diffusive flux J_e = (L_e / d_e) * kappa * (T_first - T_second)
// on orthogonal SCVT Voronoi-Delaunay dual edges (Droniou 2014; Ringler et al. 2010).
// Never caps physical diffusivity; stiff geological steps use the GPU Chebyshev matrix-exponential solver
// (Tal-Ezer & Kosloff 1984; Bergamaschi & Vianello 2000) while non-stiff steps evaluate this exact flux inline.
float computePassiveMantleEdgeDiffusiveFluxGpu(
    float diffusivitySquareMetersPerSecond,
    float firstScalarKelvin,
    float secondScalarKelvin,
    float edgeLengthMeters,
    float centerDistanceMeters
) {
    if (diffusivitySquareMetersPerSecond <= 0.0 ||
        edgeLengthMeters <= 0.0 || centerDistanceMeters <= 0.0) {
        return 0.0;
    }
    const float geometricFactor = edgeLengthMeters / max(centerDistanceMeters, 1.0);
    return geometricFactor * diffusivitySquareMetersPerSecond * (firstScalarKelvin - secondScalarKelvin);
}
