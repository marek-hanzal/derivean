// Cohesive GPU instanced face-batch allocator (~325 lines): packs variable-length chunk quad runs
// into one dynamic instanced mesh + optional shadow caster with hole reuse, origin shifting, visibility & cap runs.
import { type Group, type InstancedBufferAttribute, type InstancedBufferGeometry, type Material, Mesh, type Vector3 } from "three/webgpu";
import type { Point, Quads } from "../../../contract/GameBridge";
import { FaceWords } from "../constant/layout";
import { type Cut, capFaces, skirtFaces } from "../fn/capFaces";
import { faceGeometry } from "../fn/faceGeometry";
import { packFaces, packQuads, shiftFaces } from "../fn/packFaces";
import type { Casting } from "../type/Casting";

// A list's instances; for a chunk also its place in cubes from the anchor.
interface Run { at: number; count: number; home?: number[] }

const Caps = "caps";

// Fewer holes than this are not worth closing.
const Tidy = 4096;
// Cubes, and at least this many metres, the render origin may lie from the batch's anchor before the anchor
// follows it: a float32 matrix that far out still places a vertex within a few thousandths of a cube, and a
// face's sixteen bits still reach its chunk.
const AnchorReach = 8192;
const AnchorMetres = 1024;

// Every face list of one cube size as a single draw. Lists come and go by key; each keeps a run of the batch's
// instances, and its faces are counted from the batch's anchor, so the one mesh's matrix (the anchor in world
// doubles, the cube edge as scale) places them all. A list that leaves has its run zeroed, which draws nothing:
// a hole at the end of the batch is drawn no more, a new list takes the first hole it fits in, and the runs are
// closed up in place once half of the batch is holes. `side` is cubes along the edge of a chunk:
// anchors lie on the chunks' lattice. A batch that casts shadows has a second mesh over the same faces among the
// casters.
export function createFaceBatch(content: Group, material: Material, level: number, edge: number, side: number, casting?: Casting, yEdge = edge) {
  const runs = new Map<number | string, Run>();
  let packed = new Uint32Array(0);
  let used = 0;
  let holes = 0;
  // The zeroed stretches below `used`, by where they lie, none touching another.
  let free: { at: number; count: number }[] = [];
  let anchor: Point = [0, 0, 0];
  let cut: Cut | undefined;
  let outerCut: Cut | undefined;
  let outerCapDepth = 0;
  let capped = false;
  let posed = false;
  let lastPosX = 0, lastPosY = 0, lastPosZ = 0;
  let lastRotX = 0, lastRotY = 0, lastRotZ = 0, lastRotW = 1;
  let revision = 0;
  let mesh: Mesh<InstancedBufferGeometry> | undefined;
  let caster: Mesh<InstancedBufferGeometry> | undefined;
  let activeMaterial = material;
  let activeCasterMaterial = casting?.material;
  let meshVisible = true;
  let casterVisible = true;
  let renderOrder = 0;

  function place(body: Mesh) {
    body.frustumCulled = false;
    body.matrixAutoUpdate = false;
    body.scale.set(edge, yEdge, edge);
    body.position.set(...anchor);
    body.updateMatrix();
  }

  // Replaces the geometry: the buffer has grown or everything in it has moved.
  function rebuild() {
    const geometry = faceGeometry(packed, used);
    revision++;
    if (mesh) {
      mesh.geometry.dispose();
      mesh.geometry = geometry;
      if (caster) caster.geometry = geometry;
      return;
    }
    mesh = new Mesh(geometry, activeMaterial);
    mesh.visible = meshVisible;
    mesh.renderOrder = renderOrder;
    place(mesh);
    content.add(mesh);
    if (!casting) return;
    caster = new Mesh(geometry, activeCasterMaterial ?? casting.material);
    caster.visible = casterVisible;
    caster.layers.set(casting.layer);
    place(caster);
    casting.group.add(caster);
  }

  function touch(at: number, count: number) {
    if (!mesh) return;
    const faces = mesh.geometry.getAttribute("face") as InstancedBufferAttribute;
    faces.addUpdateRange(at * FaceWords, count * FaceWords);
    faces.needsUpdate = true;
    mesh.geometry.instanceCount = used;
    revision++;
  }

  // Closes the holes up, in the order the runs lie in.
  function tidy() {
    let next = 0;
    for (const run of [...runs.values()].sort((a, b) => a.at - b.at)) {
      packed.copyWithin(next * FaceWords, run.at * FaceWords, (run.at + run.count) * FaceWords);
      run.at = next;
      next += run.count;
    }
    used = next;
    holes = 0;
    free = [];
    touch(0, used);
  }

  // Takes a zeroed stretch into the holes, joined to those it touches, and stops drawing the holes at the end.
  function vacate(at: number, count: number) {
    let index = free.findIndex((hole) => hole.at > at);
    if (index < 0) index = free.length;
    free.splice(index, 0, { at, count });
    if (index + 1 < free.length && at + count === free[index + 1].at) free.splice(index, 2, { at, count: count + free[index + 1].count });
    if (index > 0 && free[index - 1].at + free[index - 1].count === at) free.splice(index - 1, 2, { at: free[index - 1].at, count: free[index - 1].count + free[index].count });
    holes += count;
    const last = free.at(-1);
    if (last && last.at + last.count === used) {
      used = last.at;
      holes -= last.count;
      free.pop();
    }
  }

  function remove(key: number | string) {
    const run = runs.get(key);
    if (!run) return;
    runs.delete(key);
    if (run.home) capped = false;
    packed.fill(0, run.at * FaceWords, (run.at + run.count) * FaceWords);
    vacate(run.at, run.count);
    touch(run.at, run.count);
    if (holes > Tidy && holes * 2 > used) tidy();
  }

  // Gives `count` faces a run: the first hole they fit in, or room at the end.
  function claim(key: number | string, count: number) {
    const hole = free.findIndex((stretch) => stretch.count >= count);
    if (hole >= 0) {
      const run: Run = { at: free[hole].at, count };
      if (free[hole].count === count) free.splice(hole, 1);
      else free[hole] = { at: free[hole].at + count, count: free[hole].count - count };
      holes -= count;
      runs.set(key, run);
      return run;
    }
    if ((used + count) * FaceWords > packed.length) {
      const wider = new Uint32Array(Math.max(1024, 2 ** Math.ceil(Math.log2(used + count))) * FaceWords);
      wider.set(packed.subarray(0, used * FaceWords));
      packed = wider;
      if (mesh) rebuild();
    }
    const run: Run = { at: used, count };
    runs.set(key, run);
    used += count;
    return run;
  }

  function* chunks() {
    for (const run of runs.values()) if (run.home) yield run as Required<Run>;
  }

  function show(run: Run) {
    if (mesh) touch(run.at, run.count);
    else rebuild();
  }

  function moved() {
    for (const body of [mesh, caster]) {
      body?.position.set(...anchor);
      body?.updateMatrix();
    }
    revision++;
  }

  return {
    // Chunks held.
    get lists() { return runs.size - Number(runs.has(Caps)); },
    // Grows whenever what the batch draws has changed.
    get revision() { return revision; },
    remove,
    // A chunk's quads; `origin` is the world position they count from, on the chunks' lattice except in height
    // for a sheet of water, whose odd part of a cube the faces carry as their rise.
    add(key: number | string, quads: Quads, origin: Point) {
      remove(key);
      if (!quads.length) return;
      if (!mesh) anchor = [origin[0], Math.floor(origin[1] / yEdge) * yEdge, origin[2]];
      const height = (origin[1] - anchor[1]) / yEdge;
      const run = claim(key, quads.length / 2);
      run.home = [Math.round((origin[0] - anchor[0]) / edge), Math.floor(height), Math.round((origin[2] - anchor[2]) / edge)];
      packQuads(quads, level, run.home, Math.floor((height - Math.floor(height)) * 256), packed, run.at);
      capped = false;
      show(run);
    },
    // A face list counted from the batch's own anchor, for a batch that holds nothing else.
    fill(key: number | string, faces: Int16Array, words: number, origin: Point) {
      remove(key);
      const count = Math.floor(faces.length / words);
      if (!count) return;
      if (!mesh) anchor = origin;
      const run = claim(key, count);
      packFaces(faces, words, level, packed, run.at);
      show(run);
    },
    // Keeps the anchor near the render origin, which is in world metres.
    follow(origin: Vector3) {
      if (!mesh || (Math.max(Math.abs(origin.x - anchor[0]), Math.abs(origin.z - anchor[2])) < Math.max(AnchorReach * edge, AnchorMetres)
        && Math.abs(origin.y - anchor[1]) < Math.max(AnchorReach * yEdge, AnchorMetres))) return;
      const lattice = edge * side;
      const latticeY = yEdge * side;
      const next: Point = [Math.round(origin.x / lattice) * lattice, Math.round(origin.y / latticeY) * latticeY, Math.round(origin.z / lattice) * lattice];
      const by = [
        Math.round((anchor[0] - next[0]) / edge),
        Math.round((anchor[1] - next[1]) / yEdge),
        Math.round((anchor[2] - next[2]) / edge),
      ];
      shiftFaces(packed, 0, used, by);
      for (const run of runs.values()) run.home = run.home?.map((value, axis) => value + by[axis]);
      capped = false;
      anchor = next;
      moved();
      tidy();
    },
    // Closes both inner hole seams (where a finer level cuts out of this batch) and outer perimeter skirts
    // (where this finer level stands higher than a coarser level outside `outerLow..outerHigh`; DREV-044).
    cap(low?: readonly number[], high?: readonly number[], outerLow?: readonly number[], outerHigh?: readonly number[], outerDepth = 0) {
      const toCut = (a?: readonly number[], b?: readonly number[]): Cut | undefined => (a && b && mesh
        ? {
            x0: Math.round((a[0] - anchor[0]) / edge),
            x1: Math.round((b[0] - anchor[0]) / edge),
            z0: Math.round((a[2] - anchor[2]) / edge),
            z1: Math.round((b[2] - anchor[2]) / edge),
          }
        : undefined);
      const sameCut = (a?: Cut, b?: Cut) => (a === b)
        || (a !== undefined && b !== undefined && a.x0 === b.x0 && a.x1 === b.x1 && a.z0 === b.z0 && a.z1 === b.z1);
      const nextCut = toCut(low, high);
      const nextOuter = toCut(outerLow, outerHigh);
      const nextDepth = nextOuter ? outerDepth : 0;
      if (capped && sameCut(cut, nextCut) && sameCut(outerCut, nextOuter) && outerCapDepth === nextDepth) return;
      cut = nextCut;
      outerCut = nextOuter;
      outerCapDepth = nextDepth;
      capped = true;
      const capDepth = Math.max(8, Math.round((edge / yEdge) * 4));
      const innerFaces = cut && cut.x1 > cut.x0 && cut.z1 > cut.z0 ? capFaces(packed, chunks(), cut, level, side, capDepth) : [];
      const skirt = outerCut && outerCut.x1 > outerCut.x0 && outerCut.z1 > outerCut.z0
        ? skirtFaces(packed, chunks(), outerCut, level, side, Math.max(capDepth, outerCapDepth))
        : [];
      const faces = innerFaces.length && skirt.length
        ? innerFaces.concat(skirt)
        : (innerFaces.length ? innerFaces : skirt);
      // The caps change with every step of the finer/outer square, so their run is kept and written over; it is only
      // moved when it has become too short.
      let run = runs.get(Caps);
      if (!run && !faces.length) return;
      if (!run || run.count * FaceWords < faces.length) {
        remove(Caps);
        run = claim(Caps, Math.max(256, 2 ** Math.ceil(Math.log2(Math.max(1, faces.length / FaceWords)))));
      }
      packed.fill(0, run.at * FaceWords, (run.at + run.count) * FaceWords);
      if (faces.length) packed.set(faces, run.at * FaceWords);
      show(run);
    },
    // The mesh, for a batch whose draw order is set. Undefined while the batch is empty.
    get mesh() { return mesh; },
    get used() { return used; },
    setVisible(visible: boolean, castVis = visible) {
      if (caster && casterVisible !== castVis) revision++;
      meshVisible = visible;
      casterVisible = castVis;
      if (mesh) mesh.visible = visible;
      if (caster) caster.visible = castVis;
    },
    setMaterial(next: Material) {
      activeMaterial = next;
      if (mesh && mesh.material !== next) mesh.material = next;
    },
    setCasterSolid(solid: boolean) {
      if (!casting?.solidMaterial) return;
      const next = solid ? casting.solidMaterial : casting.material;
      activeCasterMaterial = next;
      if (caster && caster.material !== next) caster.material = next;
    },
    setRenderOrder(order: number) {
      renderOrder = order;
      if (mesh) mesh.renderOrder = order;
    },
    // Poses a batch that is a body of its own. Returns true only when position/rotation actually changed (DREV-046).
    pose(position: Point, rotation: readonly [number, number, number, number]) {
      const [px, py, pz] = position;
      const [rx, ry, rz, rw] = rotation;
      if (posed) {
        const dx = px - lastPosX, dy = py - lastPosY, dz = pz - lastPosZ;
        const qDot = Math.abs(rx * lastRotX + ry * lastRotY + rz * lastRotZ + rw * lastRotW);
        if (dx * dx + dy * dy + dz * dz <= 1e-10 && qDot >= 1 - 1e-9) return false;
      }
      posed = true;
      lastPosX = px; lastPosY = py; lastPosZ = pz;
      lastRotX = rx; lastRotY = ry; lastRotZ = rz; lastRotW = rw;
      for (const body of [mesh, caster]) {
        body?.position.set(px, py, pz);
        body?.quaternion.set(rx, ry, rz, rw);
        body?.updateMatrix();
      }
      revision++;
      return true;
    },
    dispose() {
      if (!mesh) return;
      content.remove(mesh);
      if (caster) casting?.group.remove(caster);
      mesh.geometry.dispose();
      mesh = caster = undefined;
      runs.clear();
      free = [];
      used = holes = 0;
    },
  };
}

export type FaceBatch = ReturnType<typeof createFaceBatch>;
