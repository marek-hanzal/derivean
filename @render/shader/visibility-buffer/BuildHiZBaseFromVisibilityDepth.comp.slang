// Copies unified visibilityDepthBuffer (asuint(reversedZDepth)) into Hi-Z pyramid mip 0 (R32_FLOAT).
#include "visibility-buffer/HiZPyramidBuildCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibilityDepthBuffer : register(t0, space0);
WTexture2D<float> hiZMipZeroOutput : register(u0, space1);
ConstantBuffer<HierarchicalDepthBuildUniforms> buildUniforms : register(b0, space2);
#else
ConstantBuffer<HierarchicalDepthBuildUniforms> buildUniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
WTexture2D<float> hiZMipZeroOutput;
#endif

uint loadHiZDepthBits(uint linearPixelIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(linearPixelIndex * 4u);
#else
    return visibilityDepthBuffer[linearPixelIndex];
#endif
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint widthPixels = buildUniforms.sourceAndDestinationDimensions.z;
    const uint heightPixels = buildUniforms.sourceAndDestinationDimensions.w;
    if (threadIdentifier.x >= widthPixels || threadIdentifier.y >= heightPixels) {
        return;
    }
    const uint depthBits = loadHiZDepthBits(threadIdentifier.y * widthPixels + threadIdentifier.x);
    const float reversedDepth = depthBits != 0u ? max(asfloat(depthBits), 0.0) : 0.0;
    hiZMipZeroOutput.Store(threadIdentifier.xy, reversedDepth);
}
