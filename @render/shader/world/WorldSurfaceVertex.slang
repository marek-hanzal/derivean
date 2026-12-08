#pragma once

struct VertexOutput {
    float4 clipPosition : SV_Position;
    float3 normalDirection : TEXCOORD0;
    float temperatureKelvin : TEXCOORD1;
    // Physical elevation before display relief scales the globe.
    float elevationOffsetMeters : TEXCOORD2;
    float2 cellCoordinate : TEXCOORD5;
    float3 globePosition : TEXCOORD7;
    float4 opticsOrDiagnostic : TEXCOORD8;
};
