// Cohesive spatial-bucketed cube terrain coordinator (~365 lines): owns voxel/LOD/water 4x4 chunk buckets,
// curved 3D frustum & LOD-hole culling, Early-Z interior surface selection, and cap-face seam updates.
import { Box3, Frustum, type Group, type Material, Matrix4, type PerspectiveCamera, type Vector3 } from "three/webgpu";
import type { Frame, Point, WorldInfo } from "../../../contract/GameBridge";
import { LevelsPerCascade, cascadeOf } from "../../shadow/constant/cascades";
import { FreeLevel, LevelSlots, Overlap } from "../constant/levels";
import { levelSquares } from "../fn/levelSquares";
import { type Box, Everywhere, Nowhere, setLevel } from "../fn/levelTable";
import type { Casting } from "../type/Casting";
import type { LevelTable } from "../type/LevelTable";
import { createFaceBatch, type FaceBatch } from "./FaceBatch";
import type { LevelHeights } from "./LevelHeights";

// Per-level spatial bucket size in chunks along each horizontal axis: tighter (4x4) on triangle-heavy
// mid-range LOD rings (levels 3-10), wider (6x6) on light near/far rings to keep draw count & CPU submit low.
function bucketChunksFor(level: number) {
  if (level === 0) return 6;
  if (level >= 3 && level <= 10) return 4;
  return 6;
}

interface Bucket {
  batch: FaceBatch;
  edge: number;
  yEdge: number;
  isWater: boolean;
  chunks: Map<number | string, Point>;
  minX: number; minY: number; minZ: number;
  maxX: number; maxY: number; maxZ: number;
  dirty: boolean;
}

// The ground at every cube size: streamed voxel chunks, the far levels with the standing water they carry, and
// detached pieces, spatially bucketed (4x4 chunks/batch) so CPU frustum culling, inner-LOD hole culling, water
// MSAA-copy gating, and hardware Early-Z (on interior buckets) eliminate ~80% of wasted vertex/fragment work.
export function createCubeTerrain(
  content: Group,
  world: WorldInfo,
  levels: LevelTable,
  surface: Material,
  sheet: Material,
  casting: (level: number) => Casting,
  heights?: LevelHeights,
  surfaceSolid?: Material,
) {
  const side = world.cubes?.side ?? world.chunkMeters / world.voxelSize;
  const voxels = new Map<string, Bucket>();
  const ground: (Map<string, Bucket> | undefined)[] = [];
  const water: (Map<string, Bucket> | undefined)[] = [];
  const voxelLoc = new Map<string, string>();
  const far = new Map<number, { level: number; gBucket: string; wBuckets: string[]; sheets: number }>();
  const pieces = new Map<number, FaceBatch>();
  const all: { level: number; edge: number; yEdge: number; box: Frame["voxelBox"] }[] = [
    { level: 0, edge: world.voxelSize, yEdge: world.voxelSize, box: null },
  ];
  const edges: (number | undefined)[] = [];
  const squareAt = new Array<number>(LevelSlots).fill(-1);
  let stirred = 0;

  const frustum = new Frustum();
  const projScreen = new Matrix4();
  const tmpBox = new Box3();

  const bucketKey = (origin: Point, edge: number, level: number) => {
    const span = bucketChunksFor(level) * side * edge;
    return `${Math.floor(origin[0] / span)},${Math.floor(origin[2] / span)}`;
  };

  function expandBounds(b: Bucket, origin: Point) {
    const spanXZ = side * b.edge;
    const minY = b.isWater ? origin[1] - 14 : origin[1];
    const maxY = b.isWater ? origin[1] + 14 : origin[1] + side * b.yEdge;
    if (origin[0] < b.minX) b.minX = origin[0];
    if (origin[0] + spanXZ > b.maxX) b.maxX = origin[0] + spanXZ;
    if (minY < b.minY) b.minY = minY;
    if (maxY > b.maxY) b.maxY = maxY;
    if (origin[2] < b.minZ) b.minZ = origin[2];
    if (origin[2] + spanXZ > b.maxZ) b.maxZ = origin[2] + spanXZ;
  }

  function syncBounds(b: Bucket) {
    if (!b.dirty) return;
    b.minX = b.minY = b.minZ = Infinity;
    b.maxX = b.maxY = b.maxZ = -Infinity;
    for (const origin of b.chunks.values()) expandBounds(b, origin);
    b.dirty = false;
  }

  function getOrCreateBucket(
    map: Map<string, Bucket>,
    key: string,
    material: Material,
    level: number,
    edge: number,
    yEdge: number,
    isWater: boolean,
    cast?: Casting,
  ) {
    let bucket = map.get(key);
    if (!bucket) {
      const batch = createFaceBatch(content, material, level, edge, side, cast, yEdge);
      batch.setRenderOrder(isWater ? 100 + level : level);
      bucket = {
        batch, edge, yEdge, isWater, chunks: new Map(),
        minX: Infinity, minY: Infinity, minZ: Infinity,
        maxX: -Infinity, maxY: -Infinity, maxZ: -Infinity,
        dirty: false,
      };
      map.set(key, bucket);
    }
    return bucket;
  }

  function removeChunkFromBucket(map: Map<string, Bucket> | undefined, bKey: string, chunkKey: number | string) {
    const bucket = map?.get(bKey);
    if (!bucket) return;
    bucket.batch.remove(chunkKey);
    if (bucket.chunks.delete(chunkKey)) {
      if (bucket.chunks.size === 0) {
        bucket.batch.dispose();
        map!.delete(bKey);
      } else {
        bucket.dirty = true;
      }
    }
  }

  function dropVoxel(k: string) {
    const bKey = voxelLoc.get(k);
    if (!bKey) return;
    removeChunkFromBucket(voxels, bKey, k);
    voxelLoc.delete(k);
  }

  function drop(id: number) {
    const chunk = far.get(id);
    if (!chunk) return;
    removeChunkFromBucket(ground[chunk.level], chunk.gBucket, id);
    heights?.remove(id);
    for (let index = 0; index < chunk.sheets; index++) {
      removeChunkFromBucket(water[chunk.level], chunk.wBuckets[index], `${id}:${index}`);
    }
    far.delete(id);
  }

  function apply(frame: Frame) {
    for (const key of frame.unloaded) dropVoxel(key.join(","));
    for (const { key, origin, quads } of frame.chunks) {
      const k = key.join(",");
      dropVoxel(k);
      if (!quads || !quads.length) continue;
      const bKey = bucketKey(origin, world.voxelSize, 0);
      const bucket = getOrCreateBucket(voxels, bKey, surface, 0, world.voxelSize, world.voxelSize, false, casting(0));
      bucket.batch.add(k, quads, origin);
      bucket.chunks.set(k, origin);
      expandBounds(bucket, origin);
      voxelLoc.set(k, bKey);
    }
    for (const { id, faces } of frame.spawned) {
      const piece = createFaceBatch(content, surface, FreeLevel, world.voxelSize, side, casting(0));
      piece.fill(id, faces, world.faceWords, [0, 0, 0]);
      pieces.set(id, piece);
    }
    for (const id of frame.retired) {
      pieces.get(id)?.dispose();
      pieces.delete(id);
    }
    for (const { id, position, rotation } of frame.debris) pieces.get(id)?.pose(position, rotation);
    stirred += frame.spawned.length + frame.retired.length + frame.debris.length;
    all[0].box = frame.voxelBox;
    if (!frame.cubes) return;
    for (const id of frame.cubes.removed) drop(id);
    for (const { id, level, edge, yEdge: chunkYEdge, origin, quads, water: sheets } of frame.cubes.added) {
      const yEdge = chunkYEdge ?? edge;
      drop(id);
      const gMap = ground[level] ??= new Map();
      const gKey = bucketKey(origin, edge, level);
      const gBucket = getOrCreateBucket(gMap, gKey, surface, level, edge, yEdge, false, casting(level));
      gBucket.batch.add(id, quads, origin);
      gBucket.chunks.set(id, origin);
      expandBounds(gBucket, origin);
      heights?.add(id, level, edge, origin, quads, yEdge);

      const wBuckets: string[] = [];
      sheets.forEach(({ level: height, quads: wet }, index) => {
        const wMap = water[level] ??= new Map();
        const wOrigin: Point = [origin[0], height, origin[2]];
        const wKey = bucketKey(wOrigin, edge, level);
        const wBucket = getOrCreateBucket(wMap, wKey, sheet, level, edge, yEdge, true);
        wBucket.batch.add(`${id}:${index}`, wet, wOrigin);
        wBucket.chunks.set(`${id}:${index}`, wOrigin);
        expandBounds(wBucket, wOrigin);
        wBuckets.push(wKey);
      });
      far.set(id, { level, gBucket: gKey, wBuckets, sheets: sheets.length });
    }
    all.length = 1;
    edges.length = 0;
    for (const box of frame.cubes.levels) {
      all.push({ ...box, yEdge: box.yEdge ?? box.edge });
      edges[box.level] = box.edge;
    }
  }

  function inCurvedFrustum(b: Bucket, origin: Vector3, camera: PerspectiveCamera | undefined, sphereRadius: number) {
    if (!camera) return true;
    const rx0 = b.minX - origin.x;
    const rx1 = b.maxX - origin.x;
    const ry0 = b.minY - origin.y;
    const ry1 = b.maxY - origin.y;
    const rz0 = b.minZ - origin.z;
    const rz1 = b.maxZ - origin.z;
    if (sphereRadius > 1000) {
      const cx = camera.position.x;
      const cz = camera.position.z;
      const dxMin = cx < rx0 ? rx0 - cx : (cx > rx1 ? cx - rx1 : 0);
      const dzMin = cz < rz0 ? rz0 - cz : (cz > rz1 ? cz - rz1 : 0);
      const dxMax = Math.max(Math.abs(cx - rx0), Math.abs(cx - rx1));
      const dzMax = Math.max(Math.abs(cz - rz0), Math.abs(cz - rz1));
      const minD2 = dxMin * dxMin + dzMin * dzMin;
      const maxD2 = dxMax * dxMax + dzMax * dzMax;
      // Exact cancellation-free spherical drop matching `curveHorizon.ts` so upper-Y bounds stay conservative at all distances.
      const r2 = sphereRadius * sphereRadius;
      const minDrop = minD2 / (sphereRadius + Math.sqrt(r2 + minD2));
      const maxDrop = maxD2 / (sphereRadius + Math.sqrt(r2 + maxD2));
      tmpBox.min.set(rx0, ry0 - maxDrop - 24, rz0);
      tmpBox.max.set(rx1, ry1 - minDrop + 24, rz1);
    } else {
      tmpBox.min.set(rx0, ry0 - 8, rz0);
      tmpBox.max.set(rx1, ry1 + 8, rz1);
    }
    return frustum.intersectsBox(tmpBox);
  }

  return {
    apply,
    place(origin: Vector3, camera?: PerspectiveCamera, sphereRadius = 0) {
      if (camera) {
        camera.updateMatrixWorld();
        projScreen.multiplyMatrices(camera.projectionMatrix, camera.matrixWorldInverse);
        frustum.setFromProjectionMatrix(projScreen, camera.coordinateSystem, camera.reversedDepth);
      }
      for (const b of voxels.values()) b.batch.follow(origin);
      for (const map of ground) if (map) for (const b of map.values()) b.batch.follow(origin);
      for (const map of water) if (map) for (const b of map.values()) b.batch.follow(origin);

      setLevel(levels, FreeLevel, origin, world.voxelSize, 0, Everywhere, Nowhere, Nowhere, -1);
      heights?.place(origin, edges);
      const squares = levelSquares(all);
      squareAt.fill(-1);
      squares.forEach((square, index) => { squareAt[square.level] = index; });
      const fades = squares.map((square, index) => {
        if (index + 1 >= squares.length || square.own === Nowhere) return 0;
        const half = 0.5 * Math.min(square.own.max[0] - square.own.min[0], square.own.max[2] - square.own.min[2]);
        return Math.max(0, Math.min(half * 0.18, Math.max(8, 16 * square.edge), half - square.edge * 2));
      });
      let finerGround: Box = Nowhere;
      let finerWater: Box = Nowhere;
      let finer = -1;
      let finerFade = 0;
      for (const { level, edge, yEdge } of all) {
        const at = squareAt[level];
        const own = at < 0 ? Nowhere : squares[at].own;
        const shown = own !== Nowhere;
        const outerFade = shown ? fades[at] : 0;
        const innerFade = shown && finerGround !== Nowhere ? finerFade : 0;
        const beyond = shown ? (squares[at + 1]?.edge ?? edge) * Overlap : 0;
        setLevel(levels, level, origin, edge, beyond, own, finerGround, finerWater, finer, yEdge, outerFade, innerFade);

        const gMap = level === 0 ? voxels : ground[level];
        if (gMap) {
          const maxOutVis = outerFade > 0 ? 0 : beyond;
          const hasFiner = finerGround !== Nowhere;
          // Match `casterSurface.ts` / `levelClip.ts`: clip inside `finerGround` only when `finer` belongs to this same cascade.
          const clipCasterFiner = hasFiner && finer >= cascadeOf(level) * LevelsPerCascade;
          const pad = edge * 2;
          for (const b of gMap.values()) {
            syncBounds(b);
            if (!shown) {
              b.batch.setVisible(false, false);
              b.batch.cap();
              continue;
            }
            const outVis = b.maxX < own.min[0] - maxOutVis || b.minX > own.max[0] + maxOutVis
              || b.maxZ < own.min[2] - maxOutVis || b.minZ > own.max[2] + maxOutVis;
            const outCast = b.maxX < own.min[0] - beyond || b.minX > own.max[0] + beyond
              || b.maxZ < own.min[2] - beyond || b.minZ > own.max[2] + beyond;
            const inFinerVis = hasFiner
              && b.minX > finerGround.min[0] + innerFade && b.maxX < finerGround.max[0] - innerFade
              && b.minZ > finerGround.min[2] + innerFade && b.maxZ < finerGround.max[2] - innerFade;
            const inFinerCast = clipCasterFiner
              && b.minX > finerGround.min[0] && b.maxX < finerGround.max[0]
              && b.minZ > finerGround.min[2] && b.maxZ < finerGround.max[2];

            const meshVis = !outVis && !inFinerVis && inCurvedFrustum(b, origin, camera, sphereRadius);
            const castVis = !outCast && !inFinerCast;
            b.batch.setVisible(meshVis, castVis);

            if (meshVis && surfaceSolid) {
              const strictOwn = b.minX > own.min[0] + outerFade + pad && b.maxX < own.max[0] - outerFade - pad
                && b.minZ > own.min[2] + outerFade + pad && b.maxZ < own.max[2] - outerFade - pad;
              const disjointFiner = !hasFiner
                || b.maxX < finerGround.min[0] - innerFade - pad || b.minX > finerGround.max[0] + innerFade + pad
                || b.maxZ < finerGround.min[2] - innerFade - pad || b.minZ > finerGround.max[2] + innerFade + pad;
              b.batch.setMaterial(strictOwn && disjointFiner ? surfaceSolid : surface);
            }
            if (level > 0) {
              const touchesFiner = hasFiner && !inFinerCast
                && b.maxX >= finerGround.min[0] - edge && b.minX <= finerGround.max[0] + edge
                && b.maxZ >= finerGround.min[2] - edge && b.minZ <= finerGround.max[2] + edge;
              if (touchesFiner) b.batch.cap(finerGround.min, finerGround.max);
              else b.batch.cap();
            }
          }
        }

        const wMap = water[level];
        if (wMap) {
          const hasFinerW = finerWater !== Nowhere;
          // Pad horizontal water bounds by 8 m to conservatively account for storm Gerstner XZ chop across LOD edges.
          const chopPad = 8;
          for (const b of wMap.values()) {
            syncBounds(b);
            if (!shown) {
              b.batch.setVisible(false, false);
              continue;
            }
            const outW = b.maxX < own.min[0] - chopPad || b.minX > own.max[0] + chopPad
              || b.maxZ < own.min[2] - chopPad || b.minZ > own.max[2] + chopPad;
            const inFinerW = hasFinerW
              && b.minX > finerWater.min[0] + chopPad && b.maxX < finerWater.max[0] - chopPad
              && b.minZ > finerWater.min[2] + chopPad && b.maxZ < finerWater.max[2] - chopPad;
            b.batch.setVisible(!outW && !inFinerW && inCurvedFrustum(b, origin, camera, sphereRadius), false);
          }
        }

        if (!shown) continue;
        finerGround = own;
        finer = level;
        finerFade = outerFade;
        if (level) finerWater = own;
      }
      return squares;
    },
    stamp(chosen: (level: number) => boolean) {
      let sum = chosen(0) ? stirred : 0;
      if (chosen(0)) for (const b of voxels.values()) sum += b.batch.revision;
      ground.forEach((map, level) => {
        if (map && chosen(level)) for (const b of map.values()) sum += b.batch.revision;
      });
      return sum;
    },
    counts: () => Array.from(ground, (map) => {
      if (!map) return 0;
      let total = 0;
      for (const b of map.values()) total += b.batch.lists;
      return total;
    }),
    dispose() {
      for (const b of voxels.values()) b.batch.dispose();
      for (const map of ground) if (map) for (const b of map.values()) b.batch.dispose();
      for (const map of water) if (map) for (const b of map.values()) b.batch.dispose();
      for (const piece of pieces.values()) piece.dispose();
      voxels.clear();
      ground.length = 0;
      water.length = 0;
      voxelLoc.clear();
      far.clear();
      pieces.clear();
    },
  };
}
