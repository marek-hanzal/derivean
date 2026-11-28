import { BackSide, MeshBasicNodeMaterial, type Node, type UniformNode, type Vector2 } from "three/webgpu";
import { Fn, If, cameraProjectionMatrix, cameraViewMatrix, int, max, min, modelWorldMatrix, positionWorld, vec3, vec4 } from "three/tsl";
import { LevelRows } from "../../cubes/constant/levels";
import { faceNodes } from "../../cubes/fn/faceNodes";
import { levelClip, levelRows } from "../../cubes/fn/levelClip";
import type { LevelTable } from "../../cubes/type/LevelTable";
import { horizonDropFrom } from "../../sphere/fn/curveHorizon";

// What the cubes are drawn with into a shadow map: depth alone, of the faces that look away from the sun. A ray
// of sunlight leaves solid ground only through such a face, so the nearest of them along a ray is where shadow
// begins, and the faces the sun lights are not in the map to shadow themselves. Each level is drawn where it
// owns the ground, as on screen, except that the finest level of the map fills its middle (levelClip).
// Applies the exact same spherical curvature drop (`horizonDropFrom`) as visible terrain so low-sun distant shadows
// match the curved horizon (DREV-045).
export function casterSurface(
  levels: LevelTable,
  finest: UniformNode<"float", number>,
  drawAnchor: UniformNode<"vec2", Vector2>,
  sphereRadius: UniformNode<"float", number>,
  solid = false,
) {
  const material = new MeshBasicNodeMaterial({ side: BackSide, fog: false });
  material.colorWrite = false;
  const face = faceNodes();
  material.positionNode = face.corner;

  // Vertex-stage LOD & hole culling removes out-of-box and inner-hole shadow casters before rasterization.
  const vFirst = int(face.level).mul(LevelRows);
  const vRow = (index: number): Node<"vec4"> => levels.node.element(vFirst.add(index));
  const vEdge = vRow(0).w;
  const vYEdge = vRow(3).w;
  const vMidWorld = modelWorldMatrix.mul(vec4(face.middle, 1)).xyz;
  const vPad = vec3(vEdge, vYEdge, vEdge).mul(face.halfSpan.add(0.55));
  const vPast = max(vRow(0).xyz.sub(vMidWorld), vMidWorld.sub(vRow(1).xyz)).sub(vPad);
  const vOutsideOwn = max(max(vPast.x, vPast.y), vPast.z).greaterThan(vRow(1).w);
  const vWithin = vMidWorld.sub(vRow(2).xyz).min(vRow(3).xyz.sub(vMidWorld)).sub(vPad);
  const vInsideFiner = vRow(2).w.greaterThanEqual(finest).and(min(min(vWithin.x, vWithin.y), vWithin.z).greaterThan(0));
  const vAlive = face.held.and(vOutsideOwn.not()).and(vInsideFiner.not());
  material.vertexNode = Fn(() => {
    const out = vec4(2, 2, 2, 1).toVar();
    If(vAlive, () => {
      const world = modelWorldMatrix.mul(vec4(face.corner, 1)).xyz;
      const drop = horizonDropFrom(world.xz, drawAnchor, sphereRadius);
      out.assign(cameraProjectionMatrix.mul(cameraViewMatrix.mul(vec4(world.x, world.y.sub(drop), world.z, 1))));
    });
    return out;
  })();

  // Interior shadow-caster buckets (`solid = true`) omit fragment `Discard()` to enable full hardware depth-only fast-Z!
  material.colorNode = solid
    ? vec4(0, 0, 0, 1)
    : Fn(() => {
        const { row, edge, yEdge } = levelRows(levels, face);
        levelClip(row, positionWorld.sub(face.normal.normalize().mul(vec3(edge, yEdge, edge).mul(0.01))), 2, row(1).w, finest);
        return vec4(0, 0, 0, 1);
      })();
  return material;
}
