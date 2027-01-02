#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"

// Matches SolarOpticsLayout.hpp byte-for-byte (64 bytes, std140 aligned).
struct SolarOpticsLayout {
    float4 coronaNorthAndMinimumRadius;
    float4 coronaPrimeMeridianAndMaximumRadius;
    float4 coronaPositiveLongitudeAndSolarRadiusMeters;
    float4 photosphereCenterRadianceAndLimbDarkening;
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

struct PlanetaryUmbralRefraction {
    float4 outerIrradianceAndMaximumDeflectionRadians;
    float4 coreIrradianceAndOzoneFringe;
};

// Matches SpaceSkyLayout.hpp byte-for-byte (640 bytes).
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
    PlanetaryUmbralRefraction planetaryUmbralRefraction;
    SolarOpticsLayout solarOptics;
    SolarSystemSkyLayout solarSystem;
};
