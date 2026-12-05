"""Where a point lies relative to a country, from Natural Earth's Admin-0 countries (1:10m GeoJSON of
reference_data.json), with numpy only (no GIS packages in the workflow's environment).

    areas = CountryAreas('ne_10m_admin_0_countries.geojson')
    inside, edge_km = areas.locate(lats, lons, 'United States of America')
    areas.distance_km(lats, lons, 'United States of America')   # 0 inside the country, else km to it

A ReDU Country value (allowed_terms.json) names one Natural Earth feature (by one of its names, or ALIASES); a
sovereign state includes its dependencies (United States of America: Puerto Rico, Guam ...; France: French
Polynesia, New Caledonia ...; Netherlands: Aruba, Curaçao ...). Distances use a local equirectangular
projection around each point (longitudes wrapped around it): close to the great-circle distance up to a few
hundred km, only a rough size beyond.
"""
import json

import numpy as np

# ReDU Country values that are no name of a Natural Earth feature
ALIASES = {
    'Central African Republic (CAR)': 'Central African Republic',
    'Congo, Democratic Republic of the': 'Democratic Republic of the Congo',
    'Congo, Republic of the': 'Republic of the Congo',
    'Cote dIvoire': 'Ivory Coast',
    'Eswatini (formerly Swaziland)': 'eSwatini',
    'Myanmar (formerly Burma)': 'Myanmar',
    'North Macedonia (formerly Macedonia)': 'North Macedonia',
    'Vatican City (Holy See)': 'Vatican',
}
# feature properties that hold a name of the country
NAME_FIELDS = ('ADMIN', 'NAME', 'NAME_LONG', 'FORMAL_EN', 'NAME_SORT', 'NAME_ALT', 'GEOUNIT', 'SUBUNIT', 'BRK_NAME', 'NAME_EN')
KM_PER_DEGREE = 111.195
# points per block of the point x edge arrays
BLOCK = 64


class CountryAreas:
    def __init__(self, path):
        with open(path, encoding='utf-8') as handle:
            features = json.load(handle)['features']
        edges, names, sovereign_of = {}, {}, {}
        for feature in features:
            properties = feature['properties']
            admin = properties['ADMIN']
            geometry = feature['geometry']
            polygons = geometry['coordinates'] if geometry['type'] == 'MultiPolygon' else [geometry['coordinates']]
            for polygon in polygons:
                for ring in polygon:
                    ring = np.asarray(ring, dtype=float)[:, :2]
                    edges.setdefault(admin, []).append(np.hstack([ring[:-1], ring[1:]]))
            for field in NAME_FIELDS:
                value = properties.get(field)
                if value:
                    names.setdefault(value.strip().lower(), set()).add(admin)
            sovereign_of[admin] = properties['SOVEREIGNT']
        # lon1, lat1, lon2, lat2 of every edge of a feature's rings
        self.edges = {admin: np.concatenate(parts) for admin, parts in edges.items()}
        self.names = names
        self.sovereign_of = sovereign_of
        self.dependencies = {}
        for admin, sovereign in sovereign_of.items():
            self.dependencies.setdefault(sovereign, set()).add(admin)
        self._cache = {}

    def features_of(self, country):
        """The Natural Earth features (ADMIN) of a ReDU Country value; None if it names none or several."""
        admins = self.names.get(ALIASES.get(country, country).strip().lower())
        if not admins or len(admins) != 1:
            return None
        admin = next(iter(admins))
        if self.sovereign_of.get(admin) == admin:
            return sorted(self.dependencies[admin])
        return [admin]

    def _edges(self, country):
        if country not in self._cache:
            admins = self.features_of(country)
            self._cache[country] = None if admins is None else np.concatenate([self.edges[a] for a in admins])
        return self._cache[country]

    def locate(self, lats, lons, country):
        """(inside, edge_km) per point: whether it lies inside the country, and its distance to the country's
        border or coast in km; (None, None) if the country is not known."""
        edges = self._edges(country)
        if edges is None:
            return None, None
        lats = np.asarray(lats, dtype=float)
        lons = np.asarray(lons, dtype=float)
        x1, y1, x2, y2 = (edges[:, i] for i in range(4))
        inside = np.zeros(lats.shape, dtype=bool)
        edge_km = np.empty(lats.shape)
        for start in range(0, len(lats), BLOCK):
            lat = lats[start:start + BLOCK, None]
            lon = lons[start:start + BLOCK, None]
            # inside: a ray from the point towards the east crosses the rings an odd number of times
            spans = (y1 > lat) != (y2 > lat)
            with np.errstate(divide='ignore', invalid='ignore'):
                x_cross = x1 + (lat - y1) * (x2 - x1) / (y2 - y1)
            inside[start:start + BLOCK] = (np.count_nonzero(spans & (lon < x_cross), axis=1) % 2) == 1
            # distance to the nearest edge, in a projection centred on the point
            dx1 = (x1 - lon + 180.0) % 360.0 - 180.0
            dx2 = (x2 - lon + 180.0) % 360.0 - 180.0
            scale = np.cos(np.radians(lat)) * KM_PER_DEGREE
            ax, bx = dx1 * scale, dx2 * scale
            ay, by = (y1 - lat) * KM_PER_DEGREE, (y2 - lat) * KM_PER_DEGREE
            ex, ey = bx - ax, by - ay
            length2 = ex * ex + ey * ey
            t = np.clip(-(ax * ex + ay * ey) / np.where(length2 > 0, length2, 1.0), 0.0, 1.0)
            distance = np.hypot(ax + t * ex, ay + t * ey)
            # an edge the wrap cut in two lies half the world away
            distance[np.abs(dx2 - dx1) > 180.0] = np.inf
            edge_km[start:start + BLOCK] = distance.min(axis=1)
        return inside, edge_km

    def distance_km(self, lats, lons, country):
        """Distance (km) of each point to the country: 0 inside it; NaN if the country is not known."""
        inside, edge_km = self.locate(lats, lons, country)
        if inside is None:
            return np.full(np.shape(lats), np.nan)
        return np.where(inside, 0.0, edge_km)
