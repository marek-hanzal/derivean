import type { Node, UniformNode } from "three/webgpu";
import { cameraPosition, cameraProjectionMatrix, cameraViewMatrix, dot, float, modelWorldMatrix, select, sqrt, vec4 } from "three/tsl";

// Exact spherical horizon drop (m) for a vertex at render-space world position `world`.
// Uses the cancellation-free identity sqrt(R² + d²) - R = d² / (R + sqrt(R² + d²)) scaled in km
// so float32 keeps full precision from 1 m out to 260+ km.
export function horizonDrop(world: Node<"vec3">, sphereRadius: UniformNode<"float", number>) {
  const dKm = world.xz.sub(cameraPosition.xz).mul(1e-3);
  const d2 = dot(dKm, dKm);
  const rKm = sphereRadius.mul(1e-3);
  return select(sphereRadius.greaterThan(0), d2.div(rKm.add(sqrt(rKm.mul(rKm).add(d2)))).mul(1000), float(0));
}

// Projects a tangent-frame local vertex onto the curved planet sphere in clip space while leaving
// `positionWorld` in the un-curved tangent lattice (preserving exact cube seams, shadows and clipping).
export function curveHorizonVertex(localPos: Node<"vec3">, sphereRadius: UniformNode<"float", number>) {
  const world = modelWorldMatrix.mul(vec4(localPos, 1)).xyz;
  const drop = horizonDrop(world, sphereRadius);
  return cameraProjectionMatrix.mul(cameraViewMatrix.mul(vec4(world.x, world.y.sub(drop), world.z, 1)));
}
