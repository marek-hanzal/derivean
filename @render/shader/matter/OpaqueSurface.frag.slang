#include "matter/OpaqueSurfaceVaryings.slang"

[shader("fragment")]
float4 fragmentMain(OpaqueSurfaceVaryings input) : SV_Target {
    return input.displayColor;
}
