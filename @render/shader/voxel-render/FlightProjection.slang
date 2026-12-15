struct FlightProjection {
    float4 originFromEyeAndEdge;
    float4 horizontalAndDepthSlope;
    float4 verticalAndDepthOffset;
    float4 forward;
    float4 eyeFromLattice;
};

[[vk::binding(0, 1)]] ConstantBuffer<FlightProjection> projection : register(b0, space1);

float4 flightClip(float3 fromEye) {
    const float distance = dot(projection.forward.xyz, fromEye);
    return float4(dot(projection.horizontalAndDepthSlope.xyz, fromEye),
                  dot(projection.verticalAndDepthOffset.xyz, fromEye),
                  projection.horizontalAndDepthSlope.w * distance + projection.verticalAndDepthOffset.w, distance);
}
