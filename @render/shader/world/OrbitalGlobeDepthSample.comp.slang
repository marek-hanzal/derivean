#ifdef DERIVEAN_DXIL
Sampler2D globeDepth : register(t0, space0) : register(s0, space0);
RWStructuredBuffer<float> sampledDepth : register(u0, space1);
ConstantBuffer<float4> pixelCenter : register(b0, space2);
#else
Sampler2D globeDepth;
RWStructuredBuffer<float> sampledDepth;
ConstantBuffer<float4> pixelCenter;
#endif

// Sample the rendered depth at the exact center of one drawable pixel, without filtering.
[numthreads(1, 1, 1)]
[shader("compute")]
void csMain() {
    sampledDepth[0] = globeDepth.SampleLevel(pixelCenter.xy, 0.0).r;
}
