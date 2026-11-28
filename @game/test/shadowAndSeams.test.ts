import assert from "node:assert/strict";
import test from "node:test";
import { Group, MeshBasicNodeMaterial, Vector3, type Vector4, type WebGPURenderer } from "three/webgpu";
import type { WorldInfo } from "../contract/GameBridge";
import { FaceWords, Upright } from "../src/cubes/constant/layout";
import { skirtFaces } from "../src/cubes/fn/capFaces";
import { createLevelTable } from "../src/cubes/fn/levelTable";
import { packFace, readFace } from "../src/cubes/fn/packFaces";
import { createFaceBatch } from "../src/cubes/service/FaceBatch";
import { createSunShadow } from "../src/shadow/service/SunShadow";

test("skirtFaces seals fine-higher-than-coarse perimeter seams along all four edges (DREV-044)", () => {
  const packed = new Uint32Array(FaceWords);
  // Top face at y = 33 (8.25 m at 0.25 m edge) spanning x = [0, 32], z = [0, 32] on the exact `own` boundary.
  packFace(packed, 0, Upright, false, 33, 0, 0, 32, 32, 2, 0, 0, 0, false);
  const runs = [{ at: 0, count: 1, home: [0, 0, 0] }];
  const skirts = skirtFaces(packed, runs, { x0: 0, x1: 32, z0: 0, z1: 32 }, 0, 32, 64);
  assert.equal(skirts.length / FaceWords, 4, "expected one outward skirt on each of the 4 perimeter edges");
  const out = new Uint32Array(skirts);
  const parsed = Array.from({ length: 4 }, (_, i) => readFace(out, i * FaceWords));
  assert.ok(parsed.some((f) => f.axis === 0 && f.negative && f.plane === 0 && f.sizeU === 64));
  assert.ok(parsed.some((f) => f.axis === 0 && !f.negative && f.plane === 32 && f.sizeU === 64));
  assert.ok(parsed.some((f) => f.axis === 2 && f.negative && f.plane === 0 && f.sizeV === 64));
  assert.ok(parsed.some((f) => f.axis === 2 && !f.negative && f.plane === 32 && f.sizeV === 64));
});

test("SunShadow invalidates on owned-square expansion and FaceBatch.pose ignores steady debris (DREV-046)", () => {
  const group = new Group();
  const mat = new MeshBasicNodeMaterial();
  const piece = createFaceBatch(group, mat, 0, 0.25, 32);
  piece.fill(1, new Int16Array(7), 7, [0, 0, 0]);
  const rev0 = piece.revision;
  assert.equal(piece.pose([1, 2, 3], [0, 0, 0, 1]), true);
  const rev1 = piece.revision;
  assert.equal(rev1, rev0 + 1);
  // 60 steady frames (including equivalent negated quaternion -q) must not bump revision.
  for (let i = 0; i < 60; i++) {
    assert.equal(piece.pose([1, 2, 3], i % 2 === 0 ? [0, 0, 0, 1] : [0, 0, 0, -1]), false);
  }
  assert.equal(piece.revision, rev1);
  assert.equal(piece.pose([1.05, 2, 3], [0, 0, 0, 1]), true);
  assert.equal(piece.revision, rev1 + 1);
  piece.dispose();

  const world = {
    voxelSize: 0.25,
    far: { viewDistance: 4000 },
    cubes: { viewDistance: 4000, reach: 64 },
    sphere: { radius: 6_371_000 },
  } as unknown as WorldInfo;
  const shadow = createSunShadow(world, createLevelTable());
  let draws = 0;
  const fakeRenderer = {
    setRenderTarget() {},
    render() { draws++; },
  } as unknown as WebGPURenderer;
  const origin = new Vector3(0, 0, 0);
  const eye = new Vector3(0, 10, 0);
  const sun = new Vector3(0.4, 0.8, 0.4).normalize();
  const sq = { min: [-20, 0, -20] as [number, number, number], max: [20, 10, 20] as [number, number, number] };
  shadow.cast(fakeRenderer, { origin, eye, ground: 0, sun, squares: [{ level: 0, own: sq }], stamp: () => 1 });
  assert.equal(draws, 1);
  // Steady frames: zero redraws.
  for (let i = 0; i < 10; i++) {
    shadow.cast(fakeRenderer, { origin, eye, ground: 0, sun, squares: [{ level: 0, own: sq }], stamp: () => 1 });
  }
  assert.equal(draws, 1);
  // Expand owned square in place without moving eye/sun/stamp: must invalidate and update nodes.squares!
  sq.min = [-40, 0, -40];
  sq.max = [40, 10, 40];
  shadow.cast(fakeRenderer, { origin, eye, ground: 0, sun, squares: [{ level: 0, own: sq }], stamp: () => 1 });
  assert.equal(draws, 2, "expanding owned square must redraw cascade");
  const uniformSq = shadow.nodes.squares.array[0] as Vector4;
  assert.deepEqual([uniformSq.x, uniformSq.y, uniformSq.z, uniformSq.w], [-40, -40, 40, 40]);
  shadow.dispose();
  mat.dispose();
});
