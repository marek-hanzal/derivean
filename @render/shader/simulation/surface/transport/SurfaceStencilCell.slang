#pragma once

struct CompactStencilCell {
    float4 kinematicsAndEnthalpy;    // x = fluidDepth, y = momentumEast, z = momentumNorth, w = enthalpyHigh
    float4 thermodynamicsAndBedrock; // x = solidFraction, y = bedrockElevation, z = enthalpyLow, w = 0
};
