module CloudRay;

public float2 rayAltShell(float h0, float dy, float H, float R) {
    float b = (R + h0) * dy;
    float c = (h0 - H) * (2.0 * R + h0 + H);
    float disc = b * b - c;
    if (disc <= 0.0) return float2(-1.0, -1.0);
    float s = sqrt(disc);
    float t0, t1;
    if (b >= 0.0) {
        t0 = -b - s;
        t1 = -c / max(b + s, 1e-4);
    } else {
        float posRoot = -b + s;
        t0 = c / max(posRoot, 1e-4);
        t1 = posRoot;
    }
    return float2(min(t0, t1), max(t0, t1));
}

// First forward intersection with a weather layer in the camera-local column.
public float2 cloudRayInterval(float eyeAlt, float dirY, float2 layer, float sphereRadius, float limit) {
    if (sphereRadius > 1000.0) {
        float2 top = rayAltShell(eyeAlt, dirY, layer.y, sphereRadius);
        if (top.y <= 0.0) return float2(1.0, 0.0);
        float2 base = rayAltShell(eyeAlt, dirY, layer.x, sphereRadius);
        if (eyeAlt < layer.x) {
            if (base.y <= 0.0) return float2(1.0, 0.0);
            return float2(base.y, min(top.y, limit));
        }
        if (eyeAlt > layer.y) {
            if (top.x <= 0.0) return float2(1.0, 0.0);
            return float2(top.x, min(base.x > 0.0 ? base.x : top.y, limit));
        }
        return float2(0.0, min(min(base.x > 0.0 ? base.x : top.y, top.y), limit));
    }
    if (abs(dirY) > 0.00002) {
        float2 hit = (layer - eyeAlt) / dirY;
        return float2(max(min(hit.x, hit.y), 0.0), min(max(hit.x, hit.y), limit));
    }
    return eyeAlt >= layer.x && eyeAlt <= layer.y ? float2(0.0, limit) : float2(1.0, 0.0);
}
