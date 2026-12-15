#pragma once

#include <numbers>

namespace derivean::engine::tectonicRelief {

// Default Anderson (1905) fault dips for silicate friction mu = 0.60 when edge dip is unspecified.
inline constexpr double defaultThrustFaultDipRadians = 29.5 * std::numbers::pi / 180.0;
inline constexpr double defaultNormalFaultDipRadians = 60.5 * std::numbers::pi / 180.0;
inline constexpr double defaultStrikeSlipFaultDipRadians = 90.0 * std::numbers::pi / 180.0;

// Cumulative Voronoi-edge displacement thresholds and Airy isostatic landform height/width scales [m]
// (Davis, Suppe & Dahlen 1983; Weissel & Karner 1989; Turcotte & Schubert 2014 Ch. 2-3).
// Major orogenic belts and continental rifts emerge above ~20 km cumulative shortening/extension,
// leaving broad smooth cratonic plains between distinct plate-boundary mountain arcs and rift systems.
inline constexpr double minimumEdgeFaultDisplacementMeters = 20'000.0;
inline constexpr double thrustShorteningReferenceMeters = 55'000.0;
inline constexpr double maximumThrustRidgeAmplitudeMeters = 3'800.0;
inline constexpr double riftExtensionReferenceMeters = 55'000.0;
inline constexpr double maximumRiftValleyAmplitudeMeters = 2'000.0;
inline constexpr double strikeSlipOffsetReferenceMeters = 55'000.0;
inline constexpr double maximumStrikeSlipAmplitudeMeters = 850.0;

// Target single-boundary belt half-widths [m], strictly clamped per edge to stay within incident Delaunay triangles.
// Guarantee: hypot(1 + maximumArcBowFractionOfHalfWidth, connectedJunctionEndFalloffRatio) * footprintFraction
// = hypot(1.28, 0.45) * 0.58 = 0.787 < 1.0 (mathematically zero seam across Delaunay triangle boundaries).
inline constexpr double targetThrustBeltOuterHalfWidthMeters = 56'000.0;
inline constexpr double targetRiftBeltOuterHalfWidthMeters = 48'000.0;
inline constexpr double targetStrikeSlipOuterHalfWidthMeters = 30'000.0;
inline constexpr double maximumEdgeInradiusFootprintFraction = 0.58;
inline constexpr double connectedJunctionEndFalloffRatio = 0.45;
inline constexpr double maximumArcBowFractionOfHalfWidth = 0.28;

// Exact zero-mean single-boundary critical-taper Anderson thrust profile (u in [-1, +1]):
// Positive area = 0.5 * (0.22 + 0.44) = 0.33; foreland moat = -0.2145; back-arc basin = -0.1155.
inline constexpr double thrustFrontRampWidthFraction = 0.22;
inline constexpr double thrustBackSlopeWidthFraction = 0.44;
inline constexpr double thrustForelandMoatDepthRatio = 0.2145 / (0.39 * (16.0 / 15.0));
inline constexpr double thrustBackBasinDepthRatio = 0.1155 / (0.28 * (16.0 / 15.0));

// Exact zero-mean single-boundary Anderson normal rift valley profile parameters (|u| in [0, 1]):
// Graben half-area = 0.2565; flanking horst shoulder half-area = 0.30 * (16/15) * 0.8015625 = 0.2565.
inline constexpr double riftHorstCompensationRatio = 0.2565 / (0.30 * (16.0 / 15.0));

// Exact zero-mean single-boundary vertical strike-slip shear corridor parameters (|u| in [0, 1]):
// Central sag half-area = 0.20 * (8/15); paired pressure-ridge half-area = 0.30 * (16/15) * (1/3).
inline constexpr double strikeSlipPressureRidgeCompensationRatio = 1.0 / 3.0;

// 100% bedrock-anchored cantilevered 3D Anderson thrust overhang outcrop (passable above 1.75 m player clearance).
inline constexpr double minimumThrustOverhangRidgeMeters = 1'350.0;
inline constexpr double maximumThrustOverhangWidthMeters = 12.0;
inline constexpr double thrustOverhangOutcropHalfLengthMeters = 80.0;
inline constexpr double minimumOverhangOpeningMeters = 0.50;
inline constexpr double minimumOverhangRoofThicknessMeters = 2.50;
inline constexpr double overhangNoseRoofThicknessMeters = 3.25;
inline constexpr double overhangRootExtraHeightMeters = 3.50;
inline constexpr double overhangBackMergeWidthMeters = 24.0;
inline constexpr double overhangLobeRampWidthMeters = 3.0;

// Volume-conserving, resolution-independent volcanic edifice and flexural moat parameters (V_cone = (pi/3) * R^2 * H;
// Crisp 1984). Physical central-conduit feeder catchment area (~2.5e7 m^2) converts cumulative erupted deposit
// thickness into localized central shield volume strictly bounded by total erupted volume, yielding ~250 m .. 4,500 m
// edifices independently of Voronoi grid refinement without uniform height clamping.
inline constexpr double volcanicConduitCatchmentAreaSquareMeters = 2.5e7;
inline constexpr double minimumVolcanicEdificeVolumeCubicMeters = 2.5e8;
inline constexpr double maximumVolcanicEdificeHeightMeters = 6'500.0;
inline constexpr double minimumVolcanicConeRadiusMeters = 800.0;
inline constexpr double minimumVolcanicVentIncandescenceKelvin = 700.0;
inline constexpr double volcanicCalderaToConeRadiusRatio = 0.22;
inline constexpr double volcanicCalderaDepthFactor = 0.42;
inline constexpr double volcanicMoatCenterRatio = 1.25;
inline constexpr double volcanicMoatHalfWidthRatio = 0.40;
inline constexpr double volcanicMoatOuterRatio = 1.65;
inline constexpr double volcanicMoatCompensationRatio = 0.3061475;

// Liquid-fraction window over which solidified-crust landforms attenuate smoothly to zero on active magma oceans.
inline constexpr double minimumMoltenAttenuationLiquidFraction = 0.02;
inline constexpr double maximumMoltenAttenuationLiquidFraction = 0.14;

} // namespace derivean::engine::tectonicRelief
