#pragma once

// Compress bright thermal emission for the SDR preview. Scaling every channel together retains the Planck color.
[[nodiscard]]
float3 compressThermalGlobeHighlights(float3 emissionRadiance) {
    const float previewHighlightRadiance = 2.0;
    const float peakRadiance = max(emissionRadiance.r, max(emissionRadiance.g, emissionRadiance.b));
    return emissionRadiance / (1.0 + peakRadiance / previewHighlightRadiance);
}
