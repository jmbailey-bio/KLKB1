"""Indication and receipt-era stratified FAERS report and FDA label audit."""

import argparse
import csv
import hashlib
import json
import math
import re
import ssl
import statistics
import struct
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone, timedelta
from email.utils import parsedate_to_datetime
from io import BytesIO
from pathlib import Path

try:
    import certifi

    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

from scipy.stats import fisher_exact

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

from itertools import combinations
from scipy.stats import false_discovery_control

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"
UA = "KLKB1-research/1.0"
_LAST_LIVE_TS = 0.0
LIVE_PACE_SECONDS = 0.65
PED_LT18_UPPER: dict[str, str] = {
    "800": "1.8",
    "801": "18",
    "802": "216",
    "803": "939.2142857142857",
    "804": "6574.5",
    "805": "157788",
}
PED_LT6_UPPER: dict[str, str] = {
    "800": "0.6",
    "801": "6",
    "802": "72",
    "803": "313.07142857142856",
    "804": "2191.5",
    "805": "52596",
}


def _build_ped_query(upper_map: dict[str, str]) -> str:
    clauses = [
        f"(patient.patientonsetage:[0 TO {hi}}} AND patient.patientonsetageunit:{unit})"
        for unit, hi in upper_map.items()
    ]
    return "(" + " OR ".join(clauses) + ")"


PED_LT18_Q = _build_ped_query(PED_LT18_UPPER)
PED_LT6_Q = _build_ped_query(PED_LT6_UPPER)


def _validate_openfda_payload(
    data: object, url: str, is_count_query: bool, source: str = "live"
) -> dict:
    """Validate OpenFDA JSON structure identically for both live and cached responses (12-branch hardened schema guard)."""
    if not isinstance(data, dict):
        raise RuntimeError(f"Malformed {source} OpenFDA JSON (expected object) for {url}")
    if "error" in data:
        err_obj = (
            data["error"]
            if isinstance(data["error"], dict)
            else {"code": "UNKNOWN", "message": str(data["error"])}
        )
        code = str(err_obj.get("code", ""))
        msg = str(err_obj.get("message", ""))
        raise RuntimeError(f"OpenFDA {source} API error payload ({code}): {msg} for {url}")
    results = data.get("results")
    if not isinstance(results, list):
        raise RuntimeError(f"Malformed {source} OpenFDA response (missing list 'results') for {url}")
    if "meta" in data and not isinstance(data.get("meta"), dict):
        raise RuntimeError(f"Malformed {source} OpenFDA response (non-dict 'meta') for {url}")
    if is_count_query:
        for row in results:
            term = row.get("term") if isinstance(row, dict) else None
            valid_term = (
                isinstance(term, (str, int, float))
                and not isinstance(term, bool)
                and str(term).strip() != ""
            )
            if (
                not isinstance(row, dict)
                or not valid_term
                or type(row.get("count")) is not int
                or row["count"] < 0
            ):
                raise RuntimeError(f"Malformed {source} OpenFDA count row in response for {url}")
    else:
        meta = data.get("meta")
        if not isinstance(meta, dict):
            raise RuntimeError(f"Malformed {source} OpenFDA response (missing dict 'meta') for {url}")
        meta_res = meta.get("results")
        if not isinstance(meta_res, dict):
            raise RuntimeError(
                f"Malformed {source} OpenFDA response (missing dict 'meta.results') for {url}"
            )
        total = meta_res.get("total")
        if type(total) is not int or total < 0:
            raise RuntimeError(
                f"Missing non-negative integer meta.results.total in {source} OpenFDA response for {url}"
            )
    return data


def write_cache(path, payload):
    with tempfile.NamedTemporaryFile(
        mode="w", dir=path.parent, prefix=path.name, suffix=".tmp", delete=False
    ) as handle:
        tmp = Path(handle.name)
        try:
            json.dump(payload, handle)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
    tmp.replace(path)


def fetch_json(
    url: str,
    retries: int = 10,
    use_cache: bool = True,
    opener=None,
    sleep_base: float = 2.0,
    cache_dir: Path | None = None,
    pace_seconds: float | None = None,
) -> dict:
    """Strict OpenFDA JSON fetcher with polite pacing and Retry-After exponential backoff on HTTP 429/5xx.

    - Validates cached AND live JSON payloads with identical schema checks (_validate_openfda_payload).
    - Returns zero-match structure ONLY when HTTP status is strictly 404 AND error.code == 'NOT_FOUND'
      with 'no matches found' in error.message (NEVER on HTTP 200, 400, or 500).
    - Raises RuntimeError immediately on HTTP 200 error payloads, ENDPOINT_NOT_FOUND, non-404 NOT_FOUND,
      unexpected 404 NOT_FOUND, non-JSON/other 4xx, malformed cached JSON, missing meta.results.total,
      or exhausted retries.
    """
    global _LAST_LIVE_TS
    is_count_query = "count=" in urllib.parse.urlparse(url).query
    active_cache_dir = cache_dir if cache_dir is not None else CACHE_DIR
    cache_path = None
    if use_cache and (opener is None or cache_dir is not None):
        key = hashlib.sha256(url.encode("utf-8")).hexdigest()[:24]
        cache_path = active_cache_dir / f"{key}.json"
        if cache_path.exists():
            try:
                cached = json.loads(cache_path.read_text(encoding="utf-8"))
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"Corrupt cached JSON at {cache_path} for {url}") from exc
            return _validate_openfda_payload(cached, url, is_count_query, source="cached")

    def default_open(req, timeout=30):
        return urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX)

    open_fn = opener if opener is not None else default_open
    eff_pace = (
        (0.0 if opener is not None else LIVE_PACE_SECONDS) if pace_seconds is None else pace_seconds
    )
    last_err = None

    for attempt in range(retries):
        if eff_pace > 0.0:
            now = time.monotonic()
            wait_s = eff_pace - (now - _LAST_LIVE_TS)
            if wait_s > 0:
                time.sleep(wait_s)
            _LAST_LIVE_TS = time.monotonic()

        req = urllib.request.Request(url, headers={"User-Agent": UA})
        try:
            with open_fn(req, timeout=35) as resp:
                raw = resp.read().decode("utf-8", errors="replace")
            try:
                data = json.loads(raw)
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"Non-JSON HTTP 200 OpenFDA response for {url}") from exc
            validated = _validate_openfda_payload(data, url, is_count_query, source="live")
            if cache_path is not None:
                write_cache(cache_path, validated)
            return validated

        except urllib.error.HTTPError as exc:
            body = ""
            try:
                body = exc.read().decode("utf-8", errors="replace")
            except Exception:
                body = ""
            parsed_err = None
            try:
                parsed_obj = json.loads(body) if body else None
                if isinstance(parsed_obj, dict) and isinstance(parsed_obj.get("error"), dict):
                    parsed_err = parsed_obj["error"]
            except json.JSONDecodeError:
                parsed_err = None

            if parsed_err:
                code = str(parsed_err.get("code", ""))
                msg = str(parsed_err.get("message", ""))
                if exc.code == 404 and code == "NOT_FOUND" and "no matches found" in msg.lower():
                    zero = {"meta": {"results": {"total": 0}}, "results": []}
                    if cache_path is not None:
                        write_cache(cache_path, zero)
                    return zero
                if code == "NOT_FOUND" and exc.code != 404:
                    raise RuntimeError(
                        f"OpenFDA anomalous HTTP {exc.code} with NOT_FOUND payload ({msg}) for {url}"
                    )
                if code == "ENDPOINT_NOT_FOUND" or exc.code in (400, 403, 404):
                    raise RuntimeError(f"OpenFDA fatal HTTP {exc.code} ({code}): {msg} for {url}")

            if exc.code in (429, 500, 502, 503, 504):
                last_err = RuntimeError(f"OpenFDA transient HTTP {exc.code}: {body[:200]}")
                ra = None
                if exc.headers:
                    ra_hdr = exc.headers.get("Retry-After")
                    if ra_hdr and str(ra_hdr).strip().isdigit():
                        ra = float(ra_hdr)
                    elif ra_hdr:
                        try:
                            ra = max(
                                0.0,
                                (
                                    parsedate_to_datetime(ra_hdr) - datetime.now(timezone.utc)
                                ).total_seconds(),
                            )
                        except (ValueError, TypeError, OverflowError):
                            pass
                backoff = min(65.0, sleep_base * (2 ** min(attempt, 5)))
                if ra is not None:
                    backoff = max(backoff, ra)
                time.sleep(backoff)
                continue
            raise RuntimeError(f"OpenFDA non-retryable HTTP {exc.code}: {body[:200]} for {url}") from exc

        except RuntimeError:
            raise
        except Exception as exc:
            last_err = exc
            time.sleep(min(30.0, sleep_base * (attempt + 1)))

    raise RuntimeError(f"OpenFDA fetch exhausted {retries} retries for {url}: {last_err}")


def run_self_test() -> None:
    """Verify all 12 fetch_json error-handling, HTTP status, meta:null, count-row, 429 Retry-After, and cache-schema branches."""

    class _FakeResp:
        def __init__(self, payload: bytes):
            self._b = payload

        def read(self):
            return self._b

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    def make_http_err(code: int, body: str, headers: dict | None = None):
        return urllib.error.HTTPError(
            "https://api.fda.gov/drug/event.json",
            code,
            "ERR",
            headers or {},
            BytesIO(body.encode("utf-8")),
        )

    nf_body = '{"error":{"code":"NOT_FOUND","message":"No matches found!"}}'

    # 1. Legitimate HTTP 404 NOT_FOUND with "no matches found" -> zero-count dict
    res0 = fetch_json(
        "https://api.fda.gov/drug/event.json?search=test&limit=1",
        use_cache=False,
        opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(404, nf_body)),
    )
    assert res0["meta"]["results"]["total"] == 0 and res0["results"] == []

    # 2. HTTP 200 containing NOT_FOUND error payload -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: _FakeResp(nf_body.encode("utf-8")),
        )
        raise AssertionError("Should reject HTTP 200 NOT_FOUND")
    except RuntimeError:
        pass

    # 3. HTTP 400 with NOT_FOUND -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(400, nf_body)),
        )
        raise AssertionError("Should reject HTTP 400 NOT_FOUND")
    except RuntimeError:
        pass

    # 4. HTTP 500 with NOT_FOUND -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(500, nf_body)),
        )
        raise AssertionError("Should reject HTTP 500 NOT_FOUND")
    except RuntimeError:
        pass

    # 5. HTTP 404 ENDPOINT_NOT_FOUND -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/bad.json?limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(
                make_http_err(404, '{"error":{"code":"ENDPOINT_NOT_FOUND","message":"No endpoint"}}')
            ),
        )
        raise AssertionError("Should reject ENDPOINT_NOT_FOUND")
    except RuntimeError:
        pass

    # 6. HTTP 404 NOT_FOUND with unexpected message -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(
                make_http_err(404, '{"error":{"code":"NOT_FOUND","message":"Route missing"}}')
            ),
        )
        raise AssertionError("Should reject non-empty-match 404")
    except RuntimeError:
        pass

    # 7. HTTP 200 missing meta.results.total -> RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: _FakeResp(b'{"meta":{},"results":[]}'),
        )
        raise AssertionError("Should reject missing meta.results.total")
    except RuntimeError:
        pass

    # 8. HTTP 503 exhausted retries -> RuntimeError after exact retry count
    calls = {"n": 0}

    def opener_503(req, timeout=30):
        calls["n"] += 1
        raise make_http_err(503, '{"error":{"code":"SERVER_ERROR","message":"busy"}}')

    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            retries=2,
            use_cache=False,
            opener=opener_503,
            sleep_base=0.005,
        )
        raise AssertionError("Should fail on exhausted 503 retries")
    except RuntimeError:
        assert calls["n"] == 2

    # 9. Valid HTTP 200 count= query without meta.results.total -> OK
    res_c = fetch_json(
        "https://api.fda.gov/drug/event.json?search=test&count=patient.reaction.reactionmeddrapt.exact",
        use_cache=False,
        opener=lambda req, timeout=30: _FakeResp(b'{"results":[{"term":"ANXIETY","count":7}]}'),
    )
    assert res_c["results"][0]["count"] == 7

    # 10. Malformed cached JSON (missing total, meta:null, error payload, bool total) -> RuntimeError
    with tempfile.TemporaryDirectory() as tmpd:
        tmp_path = Path(tmpd)
        test_url = "https://api.fda.gov/drug/event.json?search=cachetest&limit=1"
        cache_file = tmp_path / f"{hashlib.sha256(test_url.encode('utf-8')).hexdigest()[:24]}.json"
        for bad_payload in [
            '{"results": []}',
            '{"meta": null, "results": []}',
            '{"meta": {"results": null}, "results": []}',
            nf_body,
            '{"meta": {"results": {"total": true}}, "results": []}',
        ]:
            cache_file.write_text(bad_payload, encoding="utf-8")
            try:
                fetch_json(test_url, use_cache=True, cache_dir=tmp_path)
                raise AssertionError(f"Should reject malformed cached JSON: {bad_payload}")
            except RuntimeError:
                pass

    # 11. Malformed count= rows (bad count, term:null, term:{}, meta:null) -> RuntimeError
    for bad_count_payload in [
        {"results": [{"term": "ANXIETY", "count": "bad"}]},
        {"results": [{"term": None, "count": 5}]},
        {"results": [{"term": {}, "count": 5}]},
        {"meta": None, "results": [{"term": "ANXIETY", "count": 5}]},
    ]:
        try:
            fetch_json(
                "https://api.fda.gov/drug/event.json?search=test&count=patient.reaction.reactionmeddrapt.exact",
                use_cache=False,
                opener=lambda req, timeout=30, p=bad_count_payload: _FakeResp(
                    json.dumps(p).encode("utf-8")
                ),
            )
            raise AssertionError(f"Should reject malformed count= response: {bad_count_payload}")
        except RuntimeError:
            pass

    # 12. HTTP 429 transient backoff recovery -> succeeds on 2nd attempt
    calls_429 = {"n": 0}

    def opener_429_recover(req, timeout=30):
        calls_429["n"] += 1
        if calls_429["n"] == 1:
            raise make_http_err(
                429,
                '{"error":{"code":"OVER_RATE_LIMIT","message":"rate limit"}}',
                headers={"Retry-After": "0"},
            )
        return _FakeResp(b'{"meta":{"results":{"total":42}},"results":[]}')

    res_429 = fetch_json(
        "https://api.fda.gov/drug/event.json?search=test429&limit=1",
        retries=3,
        use_cache=False,
        opener=opener_429_recover,
        sleep_base=0.005,
    )
    assert res_429["meta"]["results"]["total"] == 42 and calls_429["n"] == 2

    print(
        "SELF-TEST PASSED: all 12 fetch_json HTTP/404/200/400/500/503/429, meta:null, count-term/row, and cache-schema branches verified."
    )


def or_and_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float, float, float]:
    """Two-sided exact Fisher p-value, Woolf/Haldane-Anscombe OR & 95% CI, and proportion ratio (PR)."""
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    n1 = a + b
    n2 = c + d
    p1 = a / n1 if n1 > 0 else 0.0
    p2 = c / n2 if n2 > 0 else 0.0
    pr = (p1 / p2) if p2 > 0 else None
    if min(a, b, c, d) == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    odds_ratio = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(odds_ratio) - 1.96 * se)
    ci_hi = math.exp(math.log(odds_ratio) + 1.96 * se)
    return odds_ratio, ci_lo, ci_hi, float(pval), pr


def parse_faers_date(val: str | None) -> datetime | None:
    if not val:
        return None
    s = str(val).strip()
    if len(s) == 8 and s.isdigit():
        try:
            return datetime.strptime(s, "%Y%m%d")
        except ValueError:
            return None
    return None


def _to_es_float32(raw: object) -> float | None:
    """Match OpenFDA/Elasticsearch `patient.patientonsetage` IEEE-754 float32 field indexing."""
    try:
        v = float(str(raw).strip())
    except (TypeError, ValueError):
        return None
    if not math.isfinite(v):
        return None
    try:
        f32 = struct.unpack("<f", struct.pack("<f", v))[0]
    except OverflowError:
        return None
    return f32 if math.isfinite(f32) else None


def _is_pediatric_report(rec: dict, upper_map: dict[str, str] = PED_LT18_UPPER) -> bool:
    """Bit-for-bit OpenFDA/Elasticsearch float32 match for PED_LT18_Q / PED_LT6_Q (`[0 TO upper}`)."""
    patient = rec.get("patient", {})
    raw = patient.get("patientonsetage")
    unit = str(patient.get("patientonsetageunit") or "").strip()
    if raw is None or unit not in upper_map:
        return False
    val32 = _to_es_float32(raw)
    hi32 = _to_es_float32(upper_map[unit])
    if val32 is None or hi32 is None:
        return False
    return 0.0 <= val32 < hi32


START, END = "20260101", "20261207"
BRANDS = dict(sebetralstat="EKTERLY", donidalorsen="DAWNZERA", garadacimab="ANDEMBRY",
              lanadelumab="TAKHZYRO", berotralstat="ORLADEYO", icatibant="FIRAZYR")
ENDPOINTS = {
  "PT nausea":["NAUSEA"], "PT vomiting":["VOMITING"], "PT diarrhoea":["DIARRHOEA"],
  "GI composite":["NAUSEA","VOMITING","DIARRHOEA","ABDOMINAL PAIN","ABDOMINAL PAIN UPPER"],
  "PT electrocardiogram QT prolonged":["ELECTROCARDIOGRAM QT PROLONGED"],
  "Rhythm composite":["ELECTROCARDIOGRAM QT PROLONGED","TORSADE DE POINTES","VENTRICULAR TACHYCARDIA","ARRHYTHMIA"],
  "PT injection site pain":["INJECTION SITE PAIN"],
  "Injection site composite":["INJECTION SITE PAIN","INJECTION SITE ERYTHEMA","INJECTION SITE SWELLING","INJECTION SITE REACTION","INJECTION SITE PRURITUS"],
  "Hypersensitivity composite":["HYPERSENSITIVITY","ANAPHYLACTIC REACTION","ANAPHYLACTIC SHOCK"],
  "Platelet composite":["THROMBOCYTOPENIA","PLATELET COUNT DECREASED"],
  "Liver composite":["DRUG-INDUCED LIVER INJURY","HEPATIC FAILURE","ALANINE AMINOTRANSFERASE INCREASED","ASPARTATE AMINOTRANSFERASE INCREASED"],
  "Renal composite":["ACUTE KIDNEY INJURY","RENAL FAILURE","BLOOD CREATININE INCREASED","PROTEINURIA"],
  "Thromboembolism composite":["DEEP VEIN THROMBOSIS","PULMONARY EMBOLISM","THROMBOSIS","VENOUS THROMBOSIS"],
  "Bleeding composite":["HAEMORRHAGE","EPISTAXIS","GASTROINTESTINAL HAEMORRHAGE","HAEMATOMA"],
  "Coagulation test composite":["ACTIVATED PARTIAL THROMBOPLASTIN TIME PROLONGED","PROTHROMBIN TIME PROLONGED","INTERNATIONAL NORMALISED RATIO INCREASED"],
  "PT angioedema":["ANGIOEDEMA"], "PT drug ineffective":["DRUG INEFFECTIVE"],
  "PT hereditary angioedema":["HEREDITARY ANGIOEDEMA"],
  "PT ear pain":["EAR PAIN"],"PT dental caries":["DENTAL CARIES"],
  "Death flag":[], "Serious flag":[]}
CO = {
  "CYP3A inhibitors":"clarithromycin itraconazole ketoconazole ritonavir cobicistat posaconazole voriconazole",
  "CYP3A substrates":"midazolam tacrolimus simvastatin triazolam",
  "P-gp inducers":"rifampin rifampicin carbamazepine phenytoin",
  "CYP3A inducers":"rifampin rifampicin carbamazepine phenytoin",
  "CYP2D6 substrates":"metoprolol dextromethorphan atomoxetine desipramine",
  "P-gp substrates":"digoxin dabigatran",
  "P-gp inhibitors":"verapamil cyclosporine ciclosporin quinidine ritonavir"}
def drug_queries(drug,start=START,end=END):
    brand = BRANDS[drug]
    generic = f'patient.drug.openfda.generic_name:"{drug}"'
    terms = [generic,f'patient.drug.medicinalproduct:"{drug}"',f'patient.drug.medicinalproduct:"{brand}"',f'patient.drug.openfda.brand_name:"{brand}"']
    return [f"({x}) AND receivedate:[{start} TO {end}]" for x in (generic," OR ".join(terms))]
def request_event(search, **params):
    return fetch_json(API_EVENT + "?" + urllib.parse.urlencode(dict(search=search, **params)))
def compact(r):
    p = r["patient"]
    ds = []
    for d in p["drug"]:
        annotated = d.get("openfda") or {}
        words = " ".join([d.get("medicinalproduct",""), *annotated.get("generic_name",[]), *annotated.get("brand_name",[])]).lower()
        ds.append((words,d.get("drugindication","").lower()))
    return dict(patient={k:p.get(k) for k in ("patientonsetage","patientonsetageunit")},
                receivedate=r["receivedate"],drugs=ds, pts=frozenset(x["reactionmeddrapt"].upper() for x in p["reaction"]),
                serious=r.get("serious"), death=r.get("seriousnessdeath"),version=int(r["safetyreportversion"]))
def acquire(windows=None):
    arms,counts, reports = {},{},{}
    for drug in (windows or BRANDS):
        generic, union = drug_queries(drug,*(windows or {}).get(drug, (START,END)))
        counts[drug] = request_event(generic,limit=1)["meta"]["results"]["total"]
        lookup = request_event(union,limit=1)["meta"]
        total = lookup["results"]["total"]
        def reduce_pages(reverse):
            latest = {}
            n = 0
            for skip in sorted(range(0,total,100), reverse=reverse):
                page = request_event(union,sort="safetyreportid.exact:asc",limit=min(100,total-skip),skip=skip)
                assert page["meta"]["results"]["total"] == total
                for r in (reversed(page["results"]) if reverse else page["results"]):
                    k = r["safetyreportid"]
                    cand = compact(r)
                    n += 1
                    old = latest.get(k)
                    if old and old["version"] == cand["version"] and old != cand:
                        raise ValueError(f"Conflicting records for {k} at same version")
                    if old is None or old["version"] < cand["version"]:
                        latest[k] = cand
            assert n == total
            return latest
        latest = reduce_pages(False)
        assert latest == reduce_pages(True)
        assert len(latest) == total, ("Indexed rows versus unique IDs",drug,total,len(latest))
        for k,v in latest.items():
            if k in reports:
                assert reports[k] == v
            reports[k] = v
        arms[drug] = set(latest)
        print(drug, total, lookup.get("last_updated"), flush=True)
    return arms, counts, reports
def label_audit():
    rows = []
    for drug,brand in BRANDS.items():
        url = API_LABEL + "?" + urllib.parse.urlencode(dict(search=f'openfda.brand_name:"{brand}"',sort="effective_time:desc",limit=100))
        results = fetch_json(url)["results"]
        matches = [r for r in results if brand in [s.upper() for s in r["openfda"]["brand_name"]]]
        assert matches, (drug,"SPL missing")
        drugurl="https://api.fda.gov/drug/drugsfda.json?"+urllib.parse.urlencode(dict(search=f'products.brand_name:"{brand}"',limit=100))
        applications=fetch_json(drugurl)["results"]
        first=min(s["submission_status_date"] for app in applications for s in app["submissions"] if s["submission_type"]=="ORIG" and s["submission_status"]=="AP")
        for r in matches:
            if r["effective_time"] == matches[0]["effective_time"]:
                rows.append(dict(drug=drug,brand=brand,first_us_approval=first,set_id=r["set_id"],effective_time=r["effective_time"],query=url,
                                 **{k:"\n".join(r.get(k,[])) for k in ["boxed_warning","warnings_and_cautions","drug_interactions","drug_interactions_table","indications_and_usage","clinical_pharmacology"]}))
    export("faers_klkb1_label_audit.csv",rows)
def add_prop(row, prefix, n, total):
    assert 0 <= n <= total
    row[prefix + "_events"] = n
    row[prefix + "_total"] = total
    row[prefix + "_pct"] = 100 * n / total if total else None


def proportion(section, arm, metric, n, total, **extra):
    row = dict(section=section, arm_a=arm, endpoint=metric, **extra)
    add_prop(row, "a", n, total)
    return row


def comparison(section, arm_a, arm_b, era, ep, A, B, E):
    assert not A & B
    a, b = len(A & E), len(B & E)
    row = proportion(
        section,
        arm_a,
        ep,
        a,
        len(A),
        arm_b=arm_b,
        stratum=era,
        exact_terms=" | ".join(ENDPOINTS.get(ep, [])) or {"Death flag":"seriousnessdeath:1","Serious flag":"serious:1"}.get(ep,CO.get(ep,"")),
    )
    add_prop(row, "b", b, len(B))
    if A and B and (0 < a + b < len(A) + len(B)):
        odds, lo, hi, p, pr = or_and_ci(a, len(A) - a, b, len(B) - b)
        row.update(odds_ratio=odds, ci_lo=lo, ci_hi=hi, fisher_p=p, proportion_ratio=pr)
    return row


def export(name, rows):
    tested = [r for r in rows if r.get("fisher_p") is not None]
    for row, q in zip(
        tested, false_discovery_control([r["fisher_p"] for r in tested]) if tested else []
    ):
        row["bh_q"] = q
    if not rows:
        raise ValueError("No records")
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with (BASE_DIR / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fields)
        w.writeheader()
        w.writerows(rows)


def main():
    label_audit()
    arms,counts,reports = acquire()
    flags = {"Death flag":"death","Serious flag":"serious"}
    events = {ep:{k for k,r in reports.items() if (r[flags[ep]]=="1" if ep in flags else r["pts"].intersection(terms))} for ep,terms in ENDPOINTS.items()}
    exposures = {group:{k for k,r in reports.items() if any(re.search(r"\b"+word+r"\b",s) for s,_ in r["drugs"] for word in words.split())} for group,words in CO.items()}
    rows,ddi, restricted = [],[],{}
    for drug,ids in arms.items():
        generic, union = drug_queries(drug)
        restricted[drug] = {k for k in ids if any((drug in s or BRANDS[drug].lower() in s) and ("hereditary angio" in ind or "hereditary angioneurotic" in ind) for s,ind in reports[k]["drugs"])}
        rows.append(proportion("Coverage",drug,"generic_only",counts[drug],len(ids),generic_query=generic,full_query=union,missed_by_generic_only=len(ids)-counts[drug]))
        rows.append(proportion("Metadata",drug,"target-entry HAE indication",len(restricted[drug]),len(ids)))
        for name,limits in [("under 18",PED_LT18_UPPER),("under 6",PED_LT6_UPPER)]:
            local = sum(_is_pediatric_report(reports[k],limits) for k in ids)
            indexed = request_event(union+" AND "+_build_ped_query(limits),limit=1)["meta"]["results"]["total"]
            assert local == indexed,(drug,name,local,indexed)
            rows.append(proportion("Metadata",drug,name,local,len(ids),indexed_count=indexed))
        for ep,e in events.items():
            rows.append(proportion("Frequency",drug,ep,len(ids&e),len(ids),exact_terms=" | ".join(ENDPOINTS[ep]) or flags.get(ep)))
        for group,co in exposures.items():
            ddi.append(proportion("Co-reporting",drug,group,len(ids&co),len(ids),exact_terms=CO[group]))
            for ep in ("Rhythm composite","GI composite"):
                ddi.append(comparison("Within drug",drug+" with "+group,drug+" without "+group,"all",ep,ids&co,ids-co,events[ep]))
    rows.append(proportion("Coverage combined","all six","unique report IDs",len(reports),len(reports),
                           first_received=min(v["receivedate"] for v in reports.values()),last_received=max(v["receivedate"] for v in reports.values())))
    with (BASE_DIR/"faers_klkb1_label_audit.csv").open() as f:
        approvals={r["drug"]:r["first_us_approval"] for r in csv.DictReader(f) if r["first_us_approval"].startswith("2025")}
    windows={d:(start,(datetime.strptime(start,"%Y%m%d")+timedelta(days=364)).strftime("%Y%m%d")) for d,start in approvals.items()}
    launch,gcounts,launch_reports=acquire(windows)
    for drug,ids in launch.items():
        start,end=windows[drug]
        generic,union=drug_queries(drug,start,end)
        rows.append(proportion("First US year",drug,"generic_only",gcounts[drug],len(ids),first_date=start,last_date=end,generic_query=generic,full_query=union))
        for ep,terms in ENDPOINTS.items():
            num=sum((launch_reports[k][flags[ep]]=="1" if ep in flags else bool(launch_reports[k]["pts"].intersection(terms))) for k in ids)
            rows.append(proportion("First US year",drug,ep,num,len(ids),first_date=start,last_date=end))
    for a,b in combinations(arms,2):
        overlap = arms[a]&arms[b]
        for stratum,source in [("all",arms),("target-entry HAE",restricted)]:
            A,B = source[a]-overlap,source[b]-overlap
            for ep,e in events.items():
                row=comparison("Comparison",a,b,stratum,ep,A,B,e)
                row["dual_reports_excluded"]=len(overlap)
                rows.append(row)
            for ep,e in exposures.items():
                ddi.append(comparison("Between drugs",a,b,stratum,ep,A,B,e))
    export("faers_klkb1_results.csv",rows)
    export("faers_klkb1_ddi.csv",ddi)
if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--self-test",action="store_true")
    if parser.parse_args().self_test:
        run_self_test()
    else:
        main()
