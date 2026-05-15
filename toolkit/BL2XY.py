"""WGS84 经纬度 -> UTM 投影坐标 (Kruger n-series, 零依赖)"""
import math
import re

# WGS84
A = 6378137.0
F = 1.0 / 298.257223563
K0 = 0.9996
E0 = 500000.0

def bl2xy(lon_dd, lat_dd):
    """lon/lat (十进制度数) -> (x_m, y_m, zone, north)"""
    zone = int((lon_dd + 180) / 6) + 1
    lon0 = zone * 6 - 183       # 中央子午线(度)
    north = lat_dd >= 0
    N0 = 0.0 if north else 10000000.0

    lat = math.radians(lat_dd)
    lon = math.radians(lon_dd)
    dlon = lon - math.radians(lon0)

    n = F / (2.0 - F)
    n2 = n*n; n3 = n2*n; n4 = n3*n; n5 = n4*n; n6 = n5*n

    a0 = A / (1.0 + n) * (1.0 + n2/4.0 + n4/64.0 + n6/256.0)

    a1 = n/2 - 2/3*n2 + 5/16*n3 + 41/180*n4 - 127/288*n5 + 7891/37800*n6
    a2 = 13/48*n2 - 3/5*n3 + 557/1440*n4 + 281/630*n5 - 1983433/1935360*n6
    a3 = 61/240*n3 - 103/140*n4 + 15061/26880*n5 + 167603/181440*n6
    a4 = 49561/161280*n4 - 179/168*n5 + 6601661/7257600*n6
    a5 = 34729/80640*n5 - 3418889/1995840*n6
    a6 = 212378941/319334400*n6

    sinlat = math.sin(lat)
    t = math.sinh(math.atanh(sinlat) -
                  2*math.sqrt(n)/(1+n) * math.atanh(2*math.sqrt(n)/(1+n)*sinlat))

    xi = math.atan2(t, math.cos(dlon))
    eta = math.atanh(math.sin(dlon) / math.sqrt(1 + t*t))

    xi_p = (xi
        + a1*math.sin(2*xi)*math.cosh(2*eta)
        + a2*math.sin(4*xi)*math.cosh(4*eta)
        + a3*math.sin(6*xi)*math.cosh(6*eta)
        + a4*math.sin(8*xi)*math.cosh(8*eta)
        + a5*math.sin(10*xi)*math.cosh(10*eta)
        + a6*math.sin(12*xi)*math.cosh(12*eta))
    eta_p = (eta
        + a1*math.cos(2*xi)*math.sinh(2*eta)
        + a2*math.cos(4*xi)*math.sinh(4*eta)
        + a3*math.cos(6*xi)*math.sinh(6*eta)
        + a4*math.cos(8*xi)*math.sinh(8*eta)
        + a5*math.cos(10*xi)*math.sinh(10*eta)
        + a6*math.cos(12*xi)*math.sinh(12*eta))

    x = E0 + K0 * a0 * eta_p
    y = N0 + K0 * a0 * xi_p
    return x, y, zone, north


def parse_wkt_point(text):
    """解析 'POINT (lon lat)' -> (lon, lat)"""
    m = re.search(r'([\d.]+)\s+([\d.]+)', text)
    return (float(m.group(1)), float(m.group(2))) if m else None


def main():
    with open("map_data_bl.txt") as f:
        raw = [line.strip() for line in f if line.strip()]

    zone_info = None
    results = []
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"

    for i, line in enumerate(raw):
        lon, lat = parse_wkt_point(line)
        x, y, zone, north = bl2xy(lon, lat)
        zl = f"{zone}{'N' if north else 'S'}"
        if zone_info is None:
            zone_info = zl
        pid = letters[i] if i < len(letters) else f"P{i}"
        results.append((x, y, lon, lat, pid))

    out = "xy_result.txt"
    with open(out, "w") as f:
        f.write(f"UTM Zone: {zone_info}\n")
        f.write(f"{'#':>3} {'X (m)':>12} {'Y (m)':>12}  {'Lon':>10} {'Lat':>9}  ID\n")
        f.write("-" * 62 + "\n")
        for i, (x, y, lon, lat, pid) in enumerate(results):
            f.write(f"{i+1:>3} {x:>12.3f} {y:>12.3f}  {lon:>8.5f} {lat:>8.5f}  {pid}\n")

    print(f"OK -> {out}  ({len(results)} points, zone {zone_info})")
    for x, y, *_, pid in results:
        print(f"  {pid}: ({x:.3f}, {y:.3f})")


if __name__ == "__main__":
    main()
