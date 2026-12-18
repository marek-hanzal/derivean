"""Read the L3/L5 diagnostic export. Python standard library only."""
import bisect
import hashlib
import math
import statistics
import struct
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def columns(path, width, n):
    raw = path.read_bytes()
    require(len(raw) == width * n * 8, f"Bad dimensions: {path}")
    values = list(zip(*struct.iter_unpack('<' + 'd' * width, raw)))
    require(all(math.isfinite(x) for v in values for x in v), f"Invalid float: {path}")
    return values


def geometry(folder, edges, profile):
    n = profile["cells"]
    grid = folder / 'grid0.bin'
    require(sha(grid) == profile['grid_sha256'], f"Incompatible grid: {grid}")
    area = columns(grid, 10, n)[3]
    total = math.fsum(area)
    require(min(area) > 0 and abs(total-4*math.pi) < 1e-6, "Invalid solid angles")
    adj = [set() for _ in area]
    for line in edges.read_text().splitlines():
        a, b = map(int, line.split(','))
        require(0 <= a < b < n and b not in adj[a], "Invalid edge")
        adj[a].add(b)
        adj[b].add(a)
    require(sum(map(len,adj)) == 6*n-12 and all(len(v) in (5,6) for v in adj), "Invalid mesh")
    return [w/total for w in area], adj


def components(ids, adj, weight):
    remaining = set(ids)
    sizes = []
    while remaining:
        queue = [remaining.pop()]
        size = 0.
        while queue:
            i = queue.pop()
            size += weight[i]
            for j in adj[i]:
                if j in remaining:
                    remaining.remove(j)
                    queue.append(j)
        sizes.append(size)
    return sizes


def heights(z, weight):
    mean = math.fsum(w*x for w,x in zip(weight,z))
    centers, sorted_z = [], []
    acc = 0.
    for i in sorted(range(len(z)), key=z.__getitem__):
        centers.append(acc + weight[i]/2)
        sorted_z.append(z[i]-mean)
        acc += weight[i]
    def interpolate(q):
        j = bisect.bisect_left(centers,q)
        if j == 0:
            return sorted_z[0]
        if j == len(z):
            return sorted_z[-1]
        f = (q-centers[j-1])/(centers[j]-centers[j-1])
        return sorted_z[j-1]+f*(sorted_z[j]-sorted_z[j-1])
    return [round(interpolate((i+.5)/100),2) for i in range(100)]


def snapshot(path, weight, adj, width=6):
    n = len(weight)
    z, east, north, r, h = columns(path,width,n)[:5]
    require(min(r)>=0 and min(h)>=0, f"Negative strain or thickness: {path}")
    speed = math.sqrt(math.fsum(w*(x*x+y*y) for w,x,y in zip(weight,east,north)))
    mean = math.fsum(w*x for w,x in zip(weight,r))
    v = math.fsum(w*x for w,x in zip(weight,h))
    H = math.fsum(w*x*x for w,x in zip(weight,h))/v/1000 if v else 0.
    a80 = quiet = count = groups = None
    if mean > 0:
        quiet = 100*max(components((i for i in range(n) if r[i] < .5*mean),adj,weight), default=0.)
        ranked = sorted(range(n),key=r.__getitem__,reverse=True)
        left = .8*mean
        top = []
        area = 0.
        for i in ranked:
            top.append(i)
            if r[i]*weight[i] >= left:
                area += left/r[i]
                break
            left -= r[i]*weight[i]
            area += weight[i]
        a80 = 100*area
        count, groups = len(top), len(components(top,adj,weight))
    return dict(v=[a80,quiet,speed,H], q=heights(z,weight), active_cells=count, active_groups=groups)


def series(folder, duration):
    lines = (folder/'data.log').read_text().splitlines()
    require(lines and lines[-1]=='END 1 0',f"Incomplete run: {folder}")
    rows = [list(map(float,line.split()[1:])) for line in lines if line.startswith('D ')]
    require(len(rows)==duration, f"Wrong duration: {folder}")
    for i, row in enumerate(rows,1):
        require(len(row)==12 and row[0]==i and all(math.isfinite(x) for x in row),f"Invalid row {i}")
        require(min(row[3:7])>=0, f"Negative magnitude at {i}")
    return rows


def windows(rows, c):
    k = c['window_myr']
    def med(r):
        return [statistics.median(v[col] for v in r) for col in (3,4,5,7,9)]
    start, end = c['reference_window']
    ref = med(rows[start-1:end])
    ret = []
    for i in range(k,len(rows)+1,k):
        vals = med(rows[i-k:i])
        ratio = [x/r if r>0 else None for x,r in zip(vals,ref)]
        low = sum(x is not None and x<c['low_fraction'] for x in ratio[:3])>=2
        alert = low and i>=end+k*2 and bool(ret) and ret[-1]['low']
        ret.append(dict(t=i,values=vals,ratio=ratio,low=low,alert=alert))
    return ret

