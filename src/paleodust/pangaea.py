"""Access to PANGAEA: search, metadata parsing, download and .tab parsing.

* Search uses the public Elasticsearch endpoint (https://ws.pangaea.de/es/pangaea/_search).
* Metadata for each dataset is the PANGAEA XML (md:MetaData), stored untouched in
  03_Data/Raw/pangaea/metadata/<id>.xml
* Data are the exact PANGAEA text exports, stored untouched in
  03_Data/Raw/pangaea/tab/<id>.tab
"""
from __future__ import annotations

import io
import re
import time
import xml.etree.ElementTree as ET

import pandas as pd
import requests

from . import config

NS = {"md": "http://www.pangaea.de/MetaData"}

_session = requests.Session()
_session.headers["User-Agent"] = config.USER_AGENT


def _get(url, params=None, retries=4, timeout=60):
    for attempt in range(retries):
        try:
            r = _session.get(url, params=params, timeout=timeout)
            if r.status_code == 429 or r.status_code >= 500:
                raise requests.HTTPError(f"HTTP {r.status_code}")
            return r
        except (requests.RequestException,) as exc:  # network / server problems
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt * 2)
    return None


# ---------------------------------------------------------------------------
# Search
# ---------------------------------------------------------------------------
def search(query: str, page_size: int = 500, max_hits: int = 10000):
    """Return a list of ES hits (dicts with _id and _source.xml) for a query string."""
    hits, start = [], 0
    while start < max_hits:
        r = _get(config.ES_URL, params={"q": query, "size": page_size, "from": start,
                                        "_source": "xml,nDataPoints,sp-loginOption,sp-dataStatus"})
        r.raise_for_status()
        page = r.json()["hits"]
        hits.extend(page["hits"])
        total = page["total"] if isinstance(page["total"], int) else page["total"]["value"]
        start += page_size
        if start >= total or not page["hits"]:
            break
        time.sleep(config.REQUEST_PAUSE_S)
    return hits


def count(query: str) -> int:
    r = _get(config.ES_URL, params={"q": query, "size": 0})
    t = r.json()["hits"]["total"]
    return t if isinstance(t, int) else t["value"]


# ---------------------------------------------------------------------------
# Metadata (XML) parsing
# ---------------------------------------------------------------------------
def _txt(el, path):
    x = el.find(path, NS)
    return x.text.strip() if x is not None and x.text else None


def _fnum(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def parse_metadata(xml: str) -> dict:
    """Extract the fields we need from a PANGAEA md:MetaData XML string."""
    root = ET.fromstring(xml)
    cit = root.find("md:citation", NS)
    authors = [(_txt(a, "md:lastName") or "") + (", " + _txt(a, "md:firstName") if _txt(a, "md:firstName") else "")
               for a in cit.findall("md:author", NS)]
    uri = _txt(cit, "md:URI") or ""
    ds_id = int(re.search(r"PANGAEA\.(\d+)", uri).group(1)) if "PANGAEA." in uri else None

    refs = []
    for ref in root.findall("md:reference", NS):
        refs.append({
            "relation": ref.get("relationType"),
            "first_author": _txt(ref, "md:author/md:lastName"),
            "year": _txt(ref, "md:year"),
            "title": _txt(ref, "md:title"),
            "uri": _txt(ref, "md:URI"),
        })
    # Publication associated with the dataset: "In supplement to" first, then "Related to"
    pub = None
    for rel in ("In supplement to", "Related to", "Further details", "Source"):
        cand = [r for r in refs if r["relation"] == rel and r["uri"] and "doi.org" in (r["uri"] or "")]
        if cand:
            pub = cand[0]
            break

    events = []
    for ev in root.findall("md:event", NS):
        events.append({
            "event_label": _txt(ev, "md:label"),
            "latitude": _fnum(_txt(ev, "md:latitude")),
            "longitude": _fnum(_txt(ev, "md:longitude")),
            "elevation_m": _fnum(_txt(ev, "md:elevation")),
            "campaign": _txt(ev, "md:campaign/md:label"),
            "basis": _txt(ev, "md:basis/md:name"),
            "device": _txt(ev, "md:method/md:name"),
            "location": _txt(ev, "md:location/md:name"),
        })

    params = []
    for col in root.findall("md:matrixColumn", NS):
        p = col.find("md:parameter", NS)
        params.append({
            "col": int(col.get("col")) if col.get("col") else None,
            "name": _txt(p, "md:name"),
            "short": _txt(p, "md:shortName"),
            "unit": _txt(p, "md:unit"),
            "comment": _txt(col, "md:comment"),
            "method": _txt(col, "md:method/md:name"),
            "geocode": col.get("source") == "geocode",
        })

    return {
        "id": ds_id,
        "doi": uri.replace("https://doi.org/", ""),
        "title": _txt(cit, "md:title"),
        "authors": "; ".join(authors),
        "first_author": authors[0].split(",")[0] if authors else None,
        "year": _txt(cit, "md:year"),
        "parent_doi": (_txt(cit, "md:parentURI") or "").replace("https://doi.org/", "") or None,
        "pub_doi": (pub["uri"].split("doi.org/")[-1] if pub else None),
        "pub_first_author": pub["first_author"] if pub else None,
        "pub_year": pub["year"] if pub else None,
        "pub_title": pub["title"] if pub else None,
        "topotype": _txt(root, "md:extent/md:topoType"),
        "elevation_name": (root.find("md:extent/md:elevation", NS).get("name")
                           if root.find("md:extent/md:elevation", NS) is not None else None),
        "events": events,
        "parameters": params,
        "references": refs,
    }


# ---------------------------------------------------------------------------
# Data download + parsing
# ---------------------------------------------------------------------------
def download_tab(ds_id: int, overwrite: bool = False):
    """Download the PANGAEA text export of a dataset (kept exactly as served).

    Returns (path, status) where status is 'ok', 'cached', 'login' or 'error:<msg>'.
    """
    path = config.RAW_TAB / f"{ds_id}.tab"
    if path.exists() and path.stat().st_size > 0 and not overwrite:
        return path, "cached"
    try:
        r = _get(config.TAB_URL.format(id=ds_id), timeout=180)
    except Exception as exc:  # noqa: BLE001
        return None, f"error:{exc}"
    if r.status_code in (401, 403):
        return None, "login"
    if r.status_code != 200:
        return None, f"error:HTTP {r.status_code}"
    text = r.content.decode("utf-8", errors="replace")
    if not text.startswith("/* DATA DESCRIPTION"):
        # Collections (parent datasets) return a list of children, or an html page
        return None, "error:not a data table (collection or restricted)"
    path.write_bytes(r.content)
    time.sleep(config.REQUEST_PAUSE_S)
    return path, "ok"


_PARAM_RE = re.compile(r"^(?P<name>.*?)(?: \[(?P<unit>[^\]]*)\])? \((?P<short>[^()]*(?:\([^()]*\)[^()]*)*)\)$")


def _parse_param_line(line: str) -> dict:
    parts = line.strip().split(" * ")
    head = parts[0].strip()
    m = _PARAM_RE.match(head)
    if m:
        name, unit, short = m.group("name"), m.group("unit"), m.group("short")
    else:  # very rare: no short name
        name, unit, short = head, None, None
    info = {"name": name.strip(), "unit": unit, "short": short, "comment": None,
            "method": None, "geocode": False}
    for p in parts[1:]:
        if p.startswith("COMMENT:"):
            info["comment"] = p[len("COMMENT:"):].strip()
        elif p.startswith("METHOD/DEVICE:"):
            info["method"] = p[len("METHOD/DEVICE:"):].strip()
        elif p.strip() == "GEOCODE":
            info["geocode"] = True
    return info


def read_tab(path):
    """Read a PANGAEA .tab file.

    Returns (header_dict, columns, data) where
      header_dict: raw header fields (Citation, Event(s), ...)
      columns:     list of parameter dicts in column order (name, unit, comment, ...)
      data:        DataFrame whose columns are numbered 0..n-1 (same order as `columns`)
    """
    text = open(path, encoding="utf-8", errors="replace").read()
    end = text.find("\n*/")
    header_txt, body = text[:end], text[end + 4:]
    header, key = {}, None
    for line in header_txt.splitlines()[1:]:
        if not line.startswith("\t") and ":\t" in line:
            key, val = line.split(":\t", 1)
            header[key] = [val]
        elif key is not None:
            header[key].append(line.strip())
    columns = [_parse_param_line(l) for l in header.get("Parameter(s)", [])]
    data = pd.read_csv(io.StringIO(body), sep="\t", dtype=str, keep_default_na=False,
                       na_values=[""], quoting=3)
    if len(columns) != data.shape[1]:
        # fall back to the data header itself
        columns = [{"name": c, "unit": None, "short": c, "comment": None, "method": None,
                    "geocode": False} for c in data.columns]
    data.columns = range(data.shape[1])
    return header, columns, data
