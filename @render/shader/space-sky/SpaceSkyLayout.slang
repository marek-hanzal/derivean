#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"

struct SolarOpticsLayout {
    float4 coronaNorthAndMinimumRadius;
    float4 maximumCoronaRadiusAndSolarRadiusMeters;
    float4 photosphereCenterRadianceAndLimbDarkening;
    float4 coronaPrimeAndVolumeEnabled;
    float4 coronaPositiveLongitudeAndDensityScale;
    float4 densityVolumeSizeAndInverseLogRadialRange;
    float4 electronDensityTerms[3];
};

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
    SolarOpticsLayout solarOptics;
};
