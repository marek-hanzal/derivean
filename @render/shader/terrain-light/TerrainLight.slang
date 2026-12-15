struct LightTriangle {
    float4 originAndNormalX;
    float4 firstEdgeAndNormalY;
    float4 secondEdgeAndNormalZ;
    float4 reflectanceAndRoughness;
    float4 emissionAndGloss;
};

struct VoxelPassLighting {
    float4 directionAndIrradiance;
    float4 exposureAndTextureSize;
    float4 towardCamera;
    LightTriangle surfaces[32];
};

[[vk::binding(0, 3)]] ConstantBuffer<VoxelPassLighting> voxelLighting : register(b0, space3);

static const float inversePi = 0.3183098861837907;
static const float localReachMeters = 1.0;

float3 lightNormal(LightTriangle surface) {
    return float3(surface.originAndNormalX.w, surface.firstEdgeAndNormalY.w, surface.secondEdgeAndNormalZ.w);
}

float visibilityTolerance(float3 position) {
    // Four binary32 spacings at the receiver scale, in eye-relative or local XYZ metres.
    const float3 magnitude = abs(position);
    return 4.76837158203125e-7 * max(1.0, max(magnitude.x, max(magnitude.y, magnitude.z)));
}

// Entering crossings only. Möller and Trumbore (1997), eq. 6, with a plane-side roundoff guard.
bool intersectsLightSurface(LightTriangle surface, float3 offset, float3 direction, out float distanceMeters) {
    const float3 firstEdge = surface.firstEdgeAndNormalY.xyz;
    const float3 secondEdge = surface.secondEdgeAndNormalZ.xyz;
    const float3 perpendicular = cross(direction, secondEdge);
    const float determinant = dot(firstEdge, perpendicular);
    const float firstWeight = dot(offset, perpendicular);
    const float3 transverse = cross(offset, firstEdge);
    const float secondWeight = dot(direction, transverse);
    distanceMeters = 0;
    if (determinant <= 0 || firstWeight < 0 || secondWeight < 0 || firstWeight + secondWeight > determinant) {
        return false;
    }
    distanceMeters = dot(secondEdge, transverse) / determinant;
    return distanceMeters > 0;
}

bool stellarShadow(float3 position) {
    const float3 direction = voxelLighting.directionAndIrradiance.xyz;
    const float tolerance = visibilityTolerance(position);
    [loop]
    for (uint index = 0; index < uint(voxelLighting.towardCamera.w); ++index) {
        const LightTriangle surface = voxelLighting.surfaces[index];
        const float3 offset = position - surface.originAndNormalX.xyz;
        const float3 normal = lightNormal(surface);
        float distanceMeters;
        if (dot(normal, direction) < 0 && dot(offset, normal) > tolerance &&
            intersectsLightSurface(surface, offset, direction, distanceMeters)) {
            return true;
        }
    }
    return false;
}

// Only triangles on the receiving side can obscure a local direction. Bound the work by one
// 32-bit mask shared by all directions. The stellar ray above has no one-metre cutoff.
uint nearbySurfaces(float3 position, float3 normal) {
    uint mask = 0;
    const float tolerance = visibilityTolerance(position);
    [loop]
    for (uint index = 0; index < uint(voxelLighting.towardCamera.w); ++index) {
        const LightTriangle surface = voxelLighting.surfaces[index];
        const float3 offset = position - surface.originAndNormalX.xyz;
        const float separation = dot(offset, lightNormal(surface));
        const float3 firstEdge = surface.firstEdgeAndNormalY.xyz;
        const float3 secondEdge = surface.secondEdgeAndNormalZ.xyz;
        const float extent = max(0, max(dot(firstEdge, normal), dot(secondEdge, normal)));
        if (separation > tolerance && separation < localReachMeters && extent > dot(offset, normal) + tolerance) {
            const float3 nearest = clamp(offset, min(0, min(firstEdge, secondEdge)), max(0, max(firstEdge, secondEdge)));
            if (dot(nearest - offset, nearest - offset) < localReachMeters * localReachMeters) {
                mask |= 1u << index;
            }
        }
    }
    return mask;
}

// Visibility and incoming radiance share the first hit. A cold blocker replaces any brighter
// source behind it. Empty directions receive no radiance in the airless model.
void gatherDirection(float3 position, float3 direction, uint mask, inout float3 thermal, inout float3 stellar) {
    float nearest = localReachMeters;
    uint source = 0;
    [loop]
    while (mask != 0) {
        const uint index = firstbitlow(mask);
        mask &= mask - 1;
        const LightTriangle surface = voxelLighting.surfaces[index];
        float distanceMeters;
        if (intersectsLightSurface(surface, position - surface.originAndNormalX.xyz, direction, distanceMeters)
            && distanceMeters < nearest) {
            source = index;
            nearest = distanceMeters;
        }
    }
    if (nearest < localReachMeters) {
        const LightTriangle surface = voxelLighting.surfaces[source];
        const float weight = (1 - smoothstep(0.5, localReachMeters, nearest)) / 16;
        thermal += weight * surface.emissionAndGloss.rgb;
        const float cosine = saturate(dot(lightNormal(surface), voxelLighting.directionAndIrradiance.xyz));
        const float incident = cosine * voxelLighting.directionAndIrradiance.w;
        if (incident > 0 && !stellarShadow(position + nearest * direction)) {
            stellar += weight * (incident * inversePi) * (1 - surface.emissionAndGloss.a)
                       * surface.reflectanceAndRoughness.rgb;
        }
    }
}

// Midpoints of two equal-area annuli and eight sectors on the projected unit disk.
// The receiver is always an axis face, including each projected part of an exterior patch.
void indirectRadiance(float3 position, float3 normal, out float3 thermal, out float3 stellar) {
    thermal = 0;
    stellar = 0;
    const uint mask = nearbySurfaces(position, normal);
    if (mask == 0) {
        return;
    }
    const float3 tangent = normal.zxy;
    const float3 bitangent = normal.yzx;
    [loop]
    for (uint sector = 0; sector < 8; ++sector) {
        const float angle = (sector + 0.5) * 0.7853981633974483;
        const float3 radial = tangent * cos(angle) + bitangent * sin(angle);
        gatherDirection(position, 0.8660254037844386 * normal + 0.5 * radial, mask, thermal, stellar);
        gatherDirection(position, 0.5 * normal + 0.8660254037844386 * radial, mask, thermal, stellar);
    }
}
