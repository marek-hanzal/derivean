[shader("fragment")]
float4 fragmentMain(float4 displayColor : TEXCOORD0) : SV_Target {
    return displayColor;
}
