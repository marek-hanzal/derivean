import { BufferAttribute, BufferGeometry, Matrix4, Mesh, MeshBasicNodeMaterial, type Object3D, Vector3 } from "three/webgpu";
import { Discard, Fn, If, attribute, cameraPosition, clamp, dot, length, max, mix, normalize, positionWorld, pow, smoothstep, uniform, vec3, vec4 } from "three/tsl";
import type { SphereFrame, SphereWorldInfo } from "../../../contract/GameBridge";
import type { SkyNodes } from "../../sky/type/SkyNodes";

// Renders the full 3D icosahedral planet sphere in the eye's local ENU tangent frame.
// Centered under cameraPosition.xz so its curvature matches `curveHorizonVertex` seamlessly across
// the entire 260 km horizon regardless of offset from the anchor. Discards invisible close fragments
// and disables depthWrite so it never corrupts `sheetSurface` bedDepth or transparent water.
export function createGlobeShell(parent: Object3D, info: SphereWorldInfo, sky: SkyNodes) {
  const { radius, seaLevel, globe } = info;
  const count = globe.elevations.length;
  const positions = new Float32Array(count * 3);
  const normals = new Float32Array(count * 3);
  const oceans = new Float32Array(count);

  for (let i = 0; i < count; i++) {
    const ux = globe.positions[i * 3 + 0];
    const uy = globe.positions[i * 3 + 1];
    const uz = globe.positions[i * 3 + 2];
    const elev = globe.elevations[i];
    const drawnElev = seaLevel > -50000 ? Math.max(elev, seaLevel) : elev;
    const r = radius + drawnElev - 140;
    positions[i * 3 + 0] = ux * r;
    positions[i * 3 + 1] = uy * r;
    positions[i * 3 + 2] = uz * r;
    normals[i * 3 + 0] = ux;
    normals[i * 3 + 1] = uy;
    normals[i * 3 + 2] = uz;
    oceans[i] = seaLevel > -50000 && elev <= seaLevel + 0.5 ? 1 : 0;
  }

  const geometry = new BufferGeometry();
  geometry.setAttribute("position", new BufferAttribute(positions, 3));
  geometry.setAttribute("normal", new BufferAttribute(normals, 3));
  geometry.setAttribute("color", new BufferAttribute(globe.colors, 3));
  geometry.setAttribute("ocean", new BufferAttribute(oceans, 1));
  geometry.setIndex(new BufferAttribute(globe.indices, 1));

  const eyeAltitude = uniform(0);
  const center = uniform(new Vector3(0, -radius, 0));

  const material = new MeshBasicNodeMaterial({ fog: false, transparent: true, depthWrite: false });
  material.colorNode = Fn(() => {
    const dist = length(cameraPosition.sub(positionWorld));
    const distAlpha = smoothstep(140e3, 210e3, dist);
    const altAlpha = smoothstep(12e3, 45e3, eyeAltitude);
    const alpha = max(distAlpha, altAlpha);
    If(alpha.lessThanEqual(0.001), () => { Discard(); });

    const landAlbedo = attribute("color", "vec3");
    const isOcean = attribute("ocean", "float");
    const albedo = mix(landAlbedo, vec3(0.03, 0.14, 0.30), isOcean);
    const normal = normalize(positionWorld.sub(center));
    const toEye = normalize(cameraPosition.sub(positionWorld));

    const ndl = dot(normal, sky.skySun);
    const day = smoothstep(-0.08, 0.22, ndl);
    const diffuse = max(ndl, 0).mul(1.15).add(day.mul(0.18)).add(0.025);
    const halfVec = normalize(sky.skySun.add(toEye));
    const glint = isOcean.mul(day).mul(pow(max(dot(normal, halfVec), 0), 96)).mul(0.85);
    const limb = pow(clamp(dot(normal, toEye), 0, 1).oneMinus(), 3.2).mul(smoothstep(-0.2, 0.45, ndl));
    const atmosphere = vec3(0.24, 0.52, 0.96).mul(limb).mul(0.9);

    const lit = albedo.mul(diffuse).add(vec3(1.0, 0.96, 0.88).mul(glint)).add(atmosphere);
    return vec4(mix(lit, sky.skyHorizon, clamp(limb.mul(0.35), 0, 0.5)), alpha);
  })();

  const mesh = new Mesh(geometry, material);
  mesh.frustumCulled = false;
  mesh.matrixAutoUpdate = false;
  mesh.renderOrder = -1;
  parent.add(mesh);

  const basis = new Matrix4();
  const east = new Vector3();
  const up = new Vector3();
  const south = new Vector3();

  return {
    pose(sphere: SphereFrame, origin: Vector3, cameraPos: Vector3) {
      // Orient the sphere around the eye's radial up, keeping azimuth locked to anchor's east (pole-free).
      up.set(...sphere.ecefEye).normalize();
      east.set(...sphere.east);
      east.addScaledVector(up, -east.dot(up)).normalize();
      south.crossVectors(east, up);
      const cx = cameraPos.x;
      const cy = -radius - origin.y;
      const cz = cameraPos.z;
      basis.set(
        east.x, east.y, east.z, cx,
        up.x, up.y, up.z, cy,
        south.x, south.y, south.z, cz,
        0, 0, 0, 1,
      );
      mesh.matrix.copy(basis);
      mesh.matrixWorld.copy(basis);
      center.value.set(cx, cy, cz);
      const alt = Math.max(0, sphere.altitude - sphere.seaLevel);
      eyeAltitude.value = alt;
      // Below 1.5 km ASL, Earth's curved horizon lies < 138 km away while GlobeShell fades in over 140-210 km,
      // so hiding the 40k-triangle icosahedral shell on ground views saves full-screen discard overdraw with zero visual change.
      mesh.visible = alt > 1500;
    },
    dispose() {
      parent.remove(mesh);
      geometry.dispose();
      material.dispose();
    },
  };
}
