struct InterfaceVertexUniforms {
    float4x4 projectionMatrix;
    float4 translationAndFlags;
};

[[vk::binding(0, 1)]] ConstantBuffer<InterfaceVertexUniforms> interfaceVertexUniforms : register(b0, space1);

struct InterfaceVertexInput {
    [[vk::location(0)]] float2 positionPixels : TEXCOORD0;
    [[vk::location(1)]] float4 vertexColor : TEXCOORD1;
    [[vk::location(2)]] float2 textureCoordinate : TEXCOORD2;
};

struct InterfaceVertexOutput {
    float4 clipPosition : SV_Position;
    float4 vertexColor : TEXCOORD0;
    float2 textureCoordinate : TEXCOORD1;
};

[shader("vertex")]
InterfaceVertexOutput vertexMain(InterfaceVertexInput input) {
    InterfaceVertexOutput output;
    const float2 translatedPosition = input.positionPixels + interfaceVertexUniforms.translationAndFlags.xy;
    output.clipPosition = mul(interfaceVertexUniforms.projectionMatrix, float4(translatedPosition, 0.0, 1.0));
    output.vertexColor = input.vertexColor;
    output.textureCoordinate = input.textureCoordinate;
    return output;
}
