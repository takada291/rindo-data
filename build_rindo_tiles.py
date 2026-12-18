#!/usr/bin/env python3
"""
OpenStreetMap (Geofabrik japan-latest.osm.pbf -> osmium export geojsonseq) から
全国の林道・作業道データを抽出し、0.2度グリッド別の軽量JSONタイルを生成するスクリプト。
"""

import json
import math
import os
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone, timedelta

GRID_DEG = 0.2
SIMPLIFY_TOLERANCE_M = 1.5  # 1.5m誤差以内の頂点を間引いて軽量化（地図視認性への影響なし）

NAME_REGEX = re.compile(r"(林道|作業道|林業)")
EXCLUDE_HIGHWAYS = {"footway", "steps", "cycleway", "pedestrian", "bridleway", "corridor", "elevator"}

KEEP_TAGS = {
    "name", "name:ja", "alt_name", "ref", "highway",
    "width", "surface", "tracktype",
    "access", "motor_vehicle", "vehicle", "4wd_only",
    "maxwidth", "maxweight", "smoothness",
    "operator", "owner", "incline", "note", "description",
}


def haversine_m(lat1, lon1, lat2, lon2):
    r = 6371000.0
    p1 = math.radians(lat1)
    p2 = math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2.0 * r * math.atan2(math.sqrt(a), math.sqrt(1.0 - a))


def point_to_seg_dist_m(lat, lon, lat1, lon1, lat2, lon2, cos_lat):
    # 局所平面近似（メートル単位）で点と線分の距離を計算
    m_per_lat = 111320.0
    m_per_lon = 111320.0 * cos_lat
    x = (lon - lon1) * m_per_lon
    y = (lat - lat1) * m_per_lat
    dx = (lon2 - lon1) * m_per_lon
    dy = (lat2 - lat1) * m_per_lat
    len_sq = dx * dx + dy * dy
    if len_sq < 1e-9:
        return math.hypot(x, y)
    t = max(0.0, min(1.0, (x * dx + y * dy) / len_sq))
    px = t * dx
    py = t * dy
    return math.hypot(x - px, y - py)


def simplify_rdp(coords, tol_m=SIMPLIFY_TOLERANCE_M):
    """[lat, lon] のリストを Ramer-Douglas-Peucker 法（非再帰）で簡略化"""
    n = len(coords)
    if n <= 2 or tol_m <= 0:
        return coords

    cos_lat = math.cos(math.radians(coords[0][0]))
    keep = bytearray(n)
    keep[0] = 1
    keep[n - 1] = 1

    stack = [(0, n - 1)]
    while stack:
        s, e = stack.pop()
        if e - s <= 1:
            continue
        lat1, lon1 = coords[s]
        lat2, lon2 = coords[e]
        max_d = -1.0
        max_idx = -1
        for i in range(s + 1, e):
            d = point_to_seg_dist_m(coords[i][0], coords[i][1], lat1, lon1, lat2, lon2, cos_lat)
            if d > max_d:
                max_d = d
                max_idx = i
        if max_d > tol_m and max_idx != -1:
            keep[max_idx] = 1
            stack.append((s, max_idx))
            stack.append((max_idx, e))

    return [coords[i] for i in range(n) if keep[i]]


def compute_length_and_mid(coords):
    total = 0.0
    seg_lens = []
    for i in range(len(coords) - 1):
        d = haversine_m(coords[i][0], coords[i][1], coords[i + 1][0], coords[i + 1][1])
        seg_lens.append(d)
        total += d
    if total <= 0:
        return 0, coords[0]

    half = total / 2.0
    acc = 0.0
    for i, d in enumerate(seg_lens):
        if acc + d >= half and d > 0:
            r = (half - acc) / d
            a = coords[i]
            b = coords[i + 1]
            mid = [round(a[0] + (b[0] - a[0]) * r, 5), round(a[1] + (b[1] - a[1]) * r, 5)]
            return round(total), mid
        acc += d
    mid_pt = coords[len(coords) // 2]
    return round(total), [round(mid_pt[0], 5), round(mid_pt[1], 5)]


def collect_grid_keys(coords):
    """線分が通過する 0.2度グリッドキー (latIdx_lonIdx) の集合を返す"""
    keys = set()
    step_deg = GRID_DEG * 0.25  # 0.05度刻みで補間して跨ぎ漏れを防止
    for i in range(len(coords)):
        lat, lon = coords[i]
        keys.add((math.floor(lat / GRID_DEG), math.floor(lon / GRID_DEG)))
        if i + 1 < len(coords):
            lat2, lon2 = coords[i + 1]
            dist_deg = max(abs(lat2 - lat), abs(lon2 - lon))
            if dist_deg > step_deg:
                steps = int(math.ceil(dist_deg / step_deg))
                for k in range(1, steps):
                    r = k / steps
                    ilat = lat + (lat2 - lat) * r
                    ilon = lon + (lon2 - lon) * r
                    keys.add((math.floor(ilat / GRID_DEG), math.floor(ilon / GRID_DEG)))
    return [f"{la}_{lo}" for la, lo in keys]


def extract_way_id(feat):
    raw_id = feat.get("id")
    if isinstance(raw_id, int):
        return raw_id
    if isinstance(raw_id, str):
        m = re.search(r"(\d+)", raw_id)
        if m:
            return int(m.group(1))
    props = feat.get("properties") or {}
    for k in ("@id", "osm_id", "id"):
        v = props.get(k)
        if v is not None:
            m = re.search(r"(\d+)", str(v))
            if m:
                return int(m.group(1))
    return 0


def is_target_rindo(props):
    hw = str(props.get("highway", "")).strip().lower()
    if not hw:
        return False

    name_all = " ".join(str(props.get(k, "")) for k in ("name", "name:ja", "alt_name"))
    has_rindo_name = bool(NAME_REGEX.search(name_all))

    if has_rindo_name:
        return True
    if hw in EXCLUDE_HIGHWAYS:
        return False
    if hw == "track":
        return True
    if "forestry" in props:
        return True
    return False


def main():
    if len(sys.argv) < 3:
        print("Usage: build_rindo_tiles.py <input.geojsonseq> <output_dir>", file=sys.stderr)
        sys.exit(1)

    input_path = sys.argv[1]
    out_dir = sys.argv[2]
    tiles_dir = os.path.join(out_dir, "tiles")
    os.makedirs(tiles_dir, exist_ok=True)

    tiles = defaultdict(list)
    seen_ids = set()
    total_ways = 0
    named_routes = set()
    skipped_lines = 0

    with open(input_path, "r", encoding="utf-8") as f:
        for line in f:
            raw = line.lstrip("\x1e").strip()
            if not raw:
                continue
            try:
                feat = json.loads(raw)
            except json.JSONDecodeError:
                skipped_lines += 1
                continue

            geom = feat.get("geometry")
            if not geom or geom.get("type") != "LineString":
                continue

            props = feat.get("properties") or {}
            if not is_target_rindo(props):
                continue

            raw_coords = geom.get("coordinates")
            if not raw_coords or len(raw_coords) < 2:
                continue

            way_id = extract_way_id(feat)
            if way_id != 0:
                if way_id in seen_ids:
                    continue
                seen_ids.add(way_id)
            else:
                way_id = total_ways + 1

            # GeoJSON [lon, lat] -> Leaflet [lat, lon] へ変換
            coords = [[c[1], c[0]] for c in raw_coords if len(c) >= 2]
            if len(coords) < 2:
                continue

            length_m, mid_latlng = compute_length_and_mid(coords)
            simplified = simplify_rdp(coords, SIMPLIFY_TOLERANCE_M)
            rounded = [[round(pt[0], 5), round(pt[1], 5)] for pt in simplified]

            # 連続重複点の除去
            deduped = [rounded[0]]
            for pt in rounded[1:]:
                if pt[0] != deduped[-1][0] or pt[1] != deduped[-1][1]:
                    deduped.append(pt)
            if len(deduped) < 2:
                continue

            # 必要タグのみ抽出
            slim_tags = {}
            for k in KEEP_TAGS:
                v = props.get(k)
                if v is not None and str(v).strip() != "":
                    slim_tags[k] = str(v).strip()

            name = (slim_tags.get("name") or slim_tags.get("name:ja") or slim_tags.get("alt_name") or "").strip()
            if name:
                named_routes.add(name)

            # 最小JSONレコード（n:名称, l:延長m, m:中点, g:座標列, t:属性）
            rec = {
                "id": way_id,
                "l": length_m,
                "m": mid_latlng,
                "g": deduped,
                "t": slim_tags,
            }
            if name:
                rec["n"] = name

            grid_keys = collect_grid_keys(deduped)
            for gk in grid_keys:
                tiles[gk].append(rec)

            total_ways += 1

    # 各グリッドJSONを書き出し
    tile_keys = sorted(tiles.keys())
    total_bytes = 0
    for tk in tile_keys:
        out_path = os.path.join(tiles_dir, f"{tk}.json")
        payload = json.dumps(tiles[tk], ensure_ascii=False, separators=(",", ":"))
        with open(out_path, "w", encoding="utf-8") as tf:
            tf.write(payload)
        total_bytes += len(payload.encode("utf-8"))

    jst = timezone(timedelta(hours=9))
    updated_at = datetime.now(jst).strftime("%Y-%m-%d %H:%M JST")

    index_obj = {
        "version": 1,
        "gridDeg": GRID_DEG,
        "updatedAt": updated_at,
        "wayCount": total_ways,
        "namedRouteCount": len(named_routes),
        "tileCount": len(tile_keys),
        "totalSizeMB": round(total_bytes / (1024 * 1024), 2),
        "source": "OpenStreetMap / Geofabrik Japan (ODbL)",
        "tiles": tile_keys,
    }
    with open(os.path.join(out_dir, "index.json"), "w", encoding="utf-8") as idxf:
        json.dump(index_obj, idxf, ensure_ascii=False, separators=(",", ":"))

    # GitHub Pages 確認用ステータスページ & .nojekyll
    with open(os.path.join(out_dir, ".nojekyll"), "w", encoding="utf-8") as nf:
        nf.write("")

    status_html = f"""<!DOCTYPE html>
<html lang="ja">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>林道データ配信ステータス</title>
<style>
  body {{ font-family: sans-serif; max-width: 640px; margin: 32px auto; padding: 0 16px; color: #222; line-height: 1.6; }}
  h1 {{ color: #ad1457; border-bottom: 2px solid #ff1493; padding-bottom: 6px; font-size: 20px; }}
  table {{ width: 100%; border-collapse: collapse; margin: 16px 0; }}
  th, td {{ border: 1px solid #ddd; padding: 8px 10px; text-align: left; font-size: 14px; }}
  th {{ background: #fce4ec; width: 38%; }}
  code {{ background: #f4f4f4; padding: 2px 5px; border-radius: 3px; }}
</style>
</head>
<body>
  <h1>🛣️ 全国林道データ配信ステータス（OSM）</h1>
  <p>林業地図アプリ群（路網計画・架線計画・地図切出・林小班図）向けの事前生成グリッドJSONデータです。</p>
  <table>
    <tr><th>最終更新日時</th><td>{updated_at}</td></tr>
    <tr><th>収録区間数 (ways)</th><td>{total_ways:,} 区間</td></tr>
    <tr><th>名称あり路線数</th><td>{len(named_routes):,} 路線</td></tr>
    <tr><th>分割グリッド数</th><td>{len(tile_keys):,} タイル（{GRID_DEG}度四方）</td></tr>
    <tr><th>合計データ容量</th><td>{round(total_bytes / (1024 * 1024), 2)} MB</td></tr>
    <tr><th>インデックスJSON</th><td><a href="./index.json"><code>./index.json</code></a></td></tr>
  </table>
  <p style="font-size:12px; color:#666;">データ出典: &copy; OpenStreetMap contributors (ODbL) / Geofabrik Japan extract</p>
</body>
</html>
"""
    with open(os.path.join(out_dir, "index.html"), "w", encoding="utf-8") as hf:
        hf.write(status_html)

    # Actionsログにサマリーと福井サンプルを表示
    print(f"=== Build Completed ===")
    print(f"UpdatedAt      : {updated_at}")
    print(f"Total Ways     : {total_ways:,}")
    print(f"Named Routes   : {len(named_routes):,}")
    print(f"Total Tiles    : {len(tile_keys):,}")
    print(f"Total Size     : {total_bytes / (1024 * 1024):.2f} MB")
    print(f"Skipped Lines  : {skipped_lines}")

    fukui_sample_key = "180_681"  # 福井市〜永平寺町・大野市西部付近 (36.0-36.2N, 136.2-136.4E)
    if fukui_sample_key in tiles:
        sample_names = sorted({w["n"] for w in tiles[fukui_sample_key] if "n" in w})[:10]
        print(f"Sample tile {fukui_sample_key}: {len(tiles[fukui_sample_key])} ways, names={sample_names}")


if __name__ == "__main__":
    main()
