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

// Matches SolarSystemSkyLayout.hpp byte-for-byte (352 bytes).
// Planet order: 0=Mercury, 1=Venus, 2=Mars, 3=Jupiter, 4=Saturn, 5=Uranus, 6=Neptune.
struct SolarSystemSkyLayout {
    float4 planetDirectionAndAngularRadius[7];
    float4 planetColorAndGlintScale[7];
    float4 saturnRingNorthAndOpeningSine;
    float4 eclipticNorthAndZodiacalScale;
    float4 cometDirectionAndComaRadius;
    float4 cometIonTailAxisAndLength;
    float4 cometDustTailAxisAndIntensity;
    float4 supernovaGalacticDirectionAndIntensity;
    float4 supernovaColorAndRemnantRadius;
    float4 zodiacalWarmthAndSupernovaPhase;
};

// Matches SpaceSkyLayout.hpp byte-for-byte (688 bytes).
struct SpaceSkyLayout {
    float4 sunDirectionAndIrradianceScale;
    float4 moonDirectionAndAngularRadius;
    float4 moonSunwardDirectionAndIrradianceScale;
    float4 moonPrimeMeridianDirectionAndDistanceMeters;
    float4 moonNorthDirectionAndFill;
    float4 moonEarthshineColorAndStrength;
    float4 galacticAxisCenter;
    float4 galacticAxisEast;
    float4 galacticAxisNorth;
    EclipseGeometry eclipseGeometry;
    float4 solarDiscAndEclipseModes;
    SolarOpticsLayout solarOptics;
    SolarSystemSkyLayout solarSystem;
};
