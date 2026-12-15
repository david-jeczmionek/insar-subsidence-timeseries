"""Access to COMET LiCSAR products over public HTTPS (no login).

Frame directories on JASMIN list interferograms and epochs. Each interferogram
"directory" entry is a small HTML file with links to the actual products, which
live either under ``LiCSAR_products.public`` on JASMIN or in the CEDA archive
(``data.ceda.ac.uk``, which redirects to ``dap.ceda.ac.uk``). We always resolve
the links instead of building URLs by hand.
"""

from __future__ import annotations

import re
import time
import urllib.error
import urllib.request

BASE = "https://gws-access.jasmin.ac.uk/public/nceo_geohazards/LiCSAR_products"
USER_AGENT = "insar-ts/0.1 (research; python-urllib)"


def frame_track(frame: str) -> int:
    return int(frame[:3])


def frame_url(frame: str) -> str:
    return f"{BASE}/{frame_track(frame)}/{frame}"


# Client errors that a retry cannot fix (404 missing, 403 forbidden, ...); 408 and 429 can.
_RETRYABLE_4XX = {408, 429}


def http_get(url: str, retries: int = 4, timeout: int = 60) -> bytes:
    """GET with retries on network errors, timeouts and 5xx; other 4xx are raised at once."""
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except (urllib.error.URLError, TimeoutError) as exc:
            client_error = isinstance(exc, urllib.error.HTTPError) and 400 <= exc.code < 500
            if client_error and exc.code not in _RETRYABLE_4XX:
                raise
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))
    raise RuntimeError("unreachable")


def parse_listing(html: str, pattern: str) -> list[str]:
    """Entries of an Apache directory index whose name matches ``pattern``."""
    names = re.findall(r'href="(' + pattern + r')/?"', html)
    return sorted(set(names))


def list_pairs(frame: str) -> list[str]:
    html = http_get(f"{frame_url(frame)}/interferograms/").decode("utf-8", "replace")
    return parse_listing(html, r"\d{8}_\d{8}")


def normalise(url: str) -> str:
    """data.ceda.ac.uk answers with a redirect to dap.ceda.ac.uk; go there directly."""
    return url.replace("https://data.ceda.ac.uk/", "https://dap.ceda.ac.uk/")


def parse_links(html: str) -> dict[str, str]:
    """Map product suffix (e.g. 'geo.unw.tif') to URL from a LiCSAR link file."""
    out = {}
    for url in re.findall(r"href=['\"]([^'\"]+)['\"]", html):
        name = url.rsplit("/", 1)[-1]
        parts = name.split(".", 1)
        if len(parts) == 2:
            out[parts[1]] = normalise(url)
    return out


def pair_links(frame: str, pair: str) -> dict[str, str]:
    return parse_links(
        http_get(f"{frame_url(frame)}/interferograms/{pair}").decode("utf-8", "replace")
    )


def epoch_links(frame: str, epoch: str) -> dict[str, str]:
    return parse_links(http_get(f"{frame_url(frame)}/epochs/{epoch}").decode("utf-8", "replace"))


def metadata_url(frame: str, name: str) -> str:
    return f"{frame_url(frame)}/metadata/{frame}.{name}"


def parse_baselines(text: str) -> dict[str, float]:
    """LiCSAR ``metadata/baselines``: 'primary epoch bperp[m] btemp[d]' per line."""
    out = {}
    for line in text.splitlines():
        f = line.split()
        if len(f) >= 3 and re.fullmatch(r"\d{8}", f[1]):
            out[f[1]] = float(f[2])
    return out
