// Squares of ground (chunks, 32 columns) along each side of the ring of ground heights a far level keeps
// (LevelHeights). At the default reach (192 cubes) and CubeView (260 km at CoarsestCubes = 14), every
// level's active span fits inside 15 chunks (<= HeightBlocks = 16) with zero opposite-horizon wrap collisions.
export const HeightBlocks = 16;

// A column with no height held.
export const NoHeight = -1e30;

// Columns to either side over which the slope of the land is measured, a near and a far reach averaged: a coarse
// step stands for a slope only as wide as the steps around it, so the far reach has to span a few of them on
// gentle ground, and the near one keeps a ridge or a valley from being smeared across.
export const LandReach = [3, 8] as const;

// Columns round a square that its slopes read: the far reach on every side.
export const SlopeMargin = LandReach[1];

// Numbers a column keeps (LevelHeights): its height, the length of the slope across the near reach, and the slope
// across both reaches averaged, along x and along z.
export const SlopeWords = 4;

// Cube edges, metres, over which faces start to be lit as the land they stand for, ramped by the number of
// doublings, and the most of their light that is the land's: smooth topographic slope shading begins gently
// from 0.5 m cubes while steep cliffs keep crisp voxel rock faces.
export const LandEdges = [0.5, 6] as const;
export const LandShare = 0.85;

// Slopes, rise over run, between which the land stops being lit as a slope and its cubes keep their own light:
// the engine takes ground steeper than 45° for rock that stands as a face (CubeChunk.quads), and so does this.
export const Steep = [0.85, 1.35] as const;

// Slopes, rise over run (40° to 45°), above which snow stops lying on the land. A riser on gentler ground is the
// stair the lattice cuts into a slope the snow covers, so it is drawn with the snow its top carries; steeper, it
// is a face of rock and stays bare.
export const SnowHolds = [0.84, 1] as const;

// Cubes, of the level the slope is measured on, that a riser's cube may lie below the top of its column and still
// take the snow: a step at the surface is one cube high, or two where the slope steepens.
export const SnowDepth = 1;
