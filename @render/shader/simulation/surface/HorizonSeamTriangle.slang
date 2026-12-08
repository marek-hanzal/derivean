#pragma once

// The 48-byte payload mirrors GpuHorizonSeamTriangle.hpp. The fourth component carries a cell index bit pattern.
struct HorizonSeamTriangle {
    float4 dualBasis0AndCell0Bits;
    float4 dualBasis1AndCell1Bits;
    float4 dualBasis2AndCell2Bits;
};
