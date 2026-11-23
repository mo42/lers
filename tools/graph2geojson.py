#!/usr/bin/env python3
"""Convert the OSM boundary extract (*.graph) into GeoJSON polygons.

The .graph format lists nodes ("id:lat,lon;"), boundary segments
("id,admin_level:node,node,...;") and areas referencing segment ids. The
segments of an area are chained into closed rings; the ring with the largest
area becomes the outer boundary, the remaining rings become holes.

Coordinates are written as x = lon, y = lat in the file's integer units.

Usage: graph2geojson.py input.graph [output.geojson]
"""

import json
import sys


def parse_graph(path):
    with open(path, encoding="utf-8") as f:
        lines = [line.rstrip("\n") for line in f]

    def section(name):
        for i, line in enumerate(lines):
            if line.startswith(name + ":"):
                return i
        raise ValueError(f"{path}: missing section {name}")

    def items(name):
        """Items of a section: ';'-separated, on one or several lines."""
        i = section(name) + 1
        out = []
        while i < len(lines) and "count:" not in lines[i]:
            out += lines[i].split(";")
            i += 1
        return [item for item in out if item]

    nodes = {}
    for item in items("Nodecount"):
        if item:
            node_id, coords = item.split(":")
            lat, lon = coords.split(",")
            nodes[node_id] = (int(lon), int(lat))

    segments = {}
    for item in items("Segmentcount"):
        if item:
            head, refs = item.split(":")
            segments[head.split(",")[0]] = refs.split(",")

    i = section("Areacount")
    areas = []
    for k in range(int(lines[i].split(":")[1])):
        header = lines[i + 1 + 2 * k]
        refs = [r for r in lines[i + 2 + 2 * k].split(",") if r]
        areas.append((header.split(",")[2].split(":")[0], refs))
    return nodes, segments, areas


def chain(paths):
    """Chain node paths sharing endpoints into closed rings."""
    paths = [list(p) for p in paths if p]
    rings = []
    while paths:
        ring = paths.pop()
        while ring[0] != ring[-1]:
            for j, p in enumerate(paths):
                if p[0] == ring[-1]:
                    ring += p[1:]
                elif p[-1] == ring[-1]:
                    ring += p[-2::-1]
                else:
                    continue
                paths.pop(j)
                break
            else:
                raise ValueError("segments do not form a closed ring")
        rings.append(ring)
    return rings


def signed_area(ring):
    return 0.5 * sum(
        x0 * y1 - x1 * y0 for (x0, y0), (x1, y1) in zip(ring, ring[1:])
    )


def convert(path):
    nodes, segments, areas = parse_graph(path)
    features = []
    for name, refs in areas:
        rings = [
            [nodes[n] for n in r] for r in chain(segments[s] for s in refs)
        ]
        rings.sort(key=lambda r: -abs(signed_area(r)))
        features.append(
            {
                "type": "Feature",
                "properties": {"name": name},
                "geometry": {"type": "Polygon", "coordinates": rings},
            }
        )
    return {"type": "FeatureCollection", "features": features}


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    result = json.dumps(convert(sys.argv[1]))
    if len(sys.argv) == 3:
        with open(sys.argv[2], "w", encoding="utf-8") as f:
            f.write(result)
    else:
        print(result)
