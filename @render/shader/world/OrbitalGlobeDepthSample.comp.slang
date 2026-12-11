#ifdef DERIVEAN_DXIL
Sampler2D globeDepth : register(t0, space0) : register(s0, space0);
RWByteAddressBuffer sampledDepth : register(u0, space1);
ConstantBuffer<float4> pixelCenter : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms before writable storage buffers.
ConstantBuffer<float4> pixelCenter;
RWStructuredBuffer<float> sampledDepth;
Sampler2D globeDepth;
#endif

// Sample the rendered depth at the exact center of one drawable pixel, without filtering.
[numthreads(1, 1, 1)]
[shader("compute")]
void computeMain() {
    const float depthValue = globeDepth.SampleLevel(pixelCenter.xy, 0.0).r;
#ifdef DERIVEAN_DXIL
    sampledDepth.Store(0u, asuint(depthValue));
#else
    sampledDepth[0] = depthValue;
#endif
}
