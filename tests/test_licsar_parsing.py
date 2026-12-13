from insar_ts import licsar

LINK_FILE = (
    "<a href='https://data.ceda.ac.uk/neodc/comet/data/licsar_products/78/078A_07049_131313/"
    "20190106_20190112/20190106_20190112.geo.cc.tif'>20190106_20190112.geo.cc.tif</a><br />\n"
    "<a href='https://gws-access.jasmin.ac.uk/public/nceo_geohazards/LiCSAR_products.public/78/078A_07049_131313/"
    "interferograms/20190106_20190112/20190106_20190112.geo.unw.tif'>20190106_20190112.geo.unw.tif</a><br />\n"
)

LISTING = """
<tr><td><a href="/public/nceo_geohazards/LiCSAR_products/78/">Parent Directory</a></td></tr>
<tr><td><a href="20190106_20190112">20190106_20190112</a></td></tr>
<tr><td><a href="20190106_20190118/">20190106_20190118/</a></td></tr>
<tr><td><a href="?C=N;O=D">Name</a></td></tr>
"""


def test_parse_links_resolves_ceda_redirect():
    links = licsar.parse_links(LINK_FILE)
    assert links["geo.cc.tif"].startswith("https://dap.ceda.ac.uk/neodc/comet/")
    assert links["geo.unw.tif"].endswith("20190106_20190112.geo.unw.tif")


def test_parse_listing_with_and_without_slash():
    assert licsar.parse_listing(LISTING, r"\d{8}_\d{8}") == ["20190106_20190112", "20190106_20190118"]


def test_parse_baselines_and_metadata():
    bl = licsar.parse_baselines("20210419 20141023 10 -2370\n20210419 20141104 27 -2358\n")
    assert bl == {"20141023": 10.0, "20141104": 27.0}
    md = licsar.parse_metadata("master=20210419\navg_incidence_angle=39.6507\n")
    assert md["avg_incidence_angle"] == "39.6507"


def test_frame_url():
    assert licsar.frame_url("078A_07049_131313").endswith("/LiCSAR_products/78/078A_07049_131313")
