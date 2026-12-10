#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"

struct SpaceSkyLayout {
    float4 sunDirectionAndIrradianceScale;
    float4 moonDirectionAndAngularRadius;
    float4 moonSunwardDirectionAndIrradianceScale;
    float4 moonPrimeMeridianDirectionAndDistanceMeters;
    float4 moonNorthDirectionAndFill;
    float4 galacticAxisCenter;
    float4 galacticAxisEast;
    float4 galacticAxisNorth;
    EclipseGeometry eclipseGeometry;
    float4 solarDiscAndEclipseModes;
};
