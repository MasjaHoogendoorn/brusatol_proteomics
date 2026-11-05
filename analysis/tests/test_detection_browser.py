"""Stage 9 - the detection page driven in a real browser.

The claim these tests check is the one a reader actually relies on: click a
cell and the table below lists exactly the proteins with that detection
pattern. Nothing short of a browser can check it, because the selection,
search, sort, pagination and CSV export are all client-side.

Skipped cleanly when selenium or a browser is unavailable, so the suite still
runs on a machine without one.
"""
from __future__ import annotations

import csv
import io
import json
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pfx

CONTRAST = "A_vs_WT"


@pytest.fixture(scope="module")
def cfg():
    return pfx.load_config(str(Path(__file__).resolve().parents[1] / "config.yaml"))


@pytest.fixture(scope="module")
def page(cfg):
    p = (cfg["output_dir"] / "figures" / "detection"
         / f"detection_heatmap_{CONTRAST}.html")
    if not p.exists():
        pytest.skip("detection page not built")
    return p


@pytest.fixture(scope="module")
def driver(page):
    selenium = pytest.importorskip("selenium")
    from selenium import webdriver
    from selenium.webdriver.firefox.options import Options
    opts = Options()
    opts.add_argument("--headless")
    # the point of the exercise: no WebGL, as on the machines that broke before
    opts.set_preference("webgl.disabled", True)
    opts.set_preference("webgl.force-enabled", False)
    try:
        d = webdriver.Firefox(options=opts)
    except Exception as e:                      # no browser, no driver, no network
        pytest.skip(f"no usable browser: {type(e).__name__}")
    d.set_page_load_timeout(180)
    d.get(page.as_uri())
    from selenium.webdriver.support.ui import WebDriverWait
    WebDriverWait(d, 120).until(
        lambda b: b.execute_script(
            "var g=document.getElementById('det-plot');"
            "return !!(g && g.emit && window.DETECTION_DATA);"))
    yield d
    d.quit()


@pytest.fixture(scope="module")
def expected(cfg):
    p = cfg["output_dir"] / "detection" / f"detection_cells_{CONTRAST}.csv"
    if not p.exists():
        pytest.skip("detection CSV not built")
    return pd.read_csv(p, dtype={"protein_id": str})


def click_cell(driver, x, y):
    driver.execute_script(
        "document.getElementById('det-plot')"
        ".emit('plotly_click', {points:[{x: arguments[0], y: arguments[1]}]});", x, y)


def rows(driver):
    return driver.execute_script(
        "return Array.from(document.querySelectorAll('#d-table tbody tr'))"
        ".map(function(tr){return Array.from(tr.children)"
        ".map(function(td){return td.textContent.trim();});});")


def header(driver):
    return driver.execute_script(
        "return document.getElementById('d-sel').textContent;")


# --------------------------------------------------------------------------- #
def test_the_page_renders_without_webgl(driver):
    gl = driver.execute_script(
        "return (document.getElementById('det-plot').data||[])"
        ".filter(function(t){return t.type && t.type.indexOf('gl')>=0;}).length;")
    assert gl == 0, "a WebGL trace is on the page"
    assert driver.execute_script(
        "var c=document.createElement('canvas');"
        "return !(c.getContext('webgl')||c.getContext('experimental-webgl'));"), \
        "WebGL was not actually disabled, so this test proved nothing"
    assert driver.execute_script(
        "return document.querySelectorAll('#det-plot .cartesianlayer').length;") > 0


def test_clicking_the_extreme_cell_lists_exactly_those_proteins(driver, expected):
    """WT 5/5 detected, A 0/5 detected - the asymmetric corner that is populated."""
    want = expected[(expected.detected_reference == 5)
                    & (expected.detected_comparison == 0)]
    click_cell(driver, 5, 0)
    assert f"{len(want)} protein group" in header(driver), header(driver)
    got = rows(driver)
    assert len(got) == len(want), f"{len(got)} rows rendered for {len(want)} proteins"
    assert {r[0] for r in got} == set(want.protein_id), "wrong proteins listed"
    for r in got:
        assert r[3] == "5/5" and r[4] == "0/5", f"row does not match the cell: {r[:5]}"


def test_clicking_an_empty_cell_reports_zero_rather_than_doing_nothing(driver,
                                                                       expected):
    """A 5/5 with WT 0/5 is empty in this dataset - and that is the finding."""
    want = expected[(expected.detected_reference == 0)
                    & (expected.detected_comparison == 5)]
    assert len(want) == 0, "this contrast no longer has an empty corner; pick another"
    click_cell(driver, 0, 5)
    assert "0 protein group" in header(driver), header(driver)
    assert rows(driver) == []


def test_a_dense_cell_paginates_and_reports_the_full_total(driver, expected):
    want = expected[(expected.detected_reference == 5)
                    & (expected.detected_comparison == 5)]
    click_cell(driver, 5, 5)
    assert f"{len(want):,} protein group" in header(driver), header(driver)
    first = rows(driver)
    assert len(first) == 100, f"expected a page of 100, got {len(first)}"
    pages = driver.execute_script(
        "return document.getElementById('d-pages').textContent;")
    assert f"of {len(want):,}" in pages, pages
    driver.execute_script("document.getElementById('d-next').click();")
    assert "101" in driver.execute_script(
        "return document.getElementById('d-pages').textContent;")
    # and every page-one row genuinely carries the selected pattern
    for r in first:
        assert r[3] == "5/5" and r[4] == "5/5"


def test_every_protein_in_every_cell_carries_that_cells_pattern(driver):
    """Checked over all 36 cells at once, not just the rendered page."""
    bad = driver.execute_script("""
        var D = window.DETECTION_DATA, bad = [], n = 0;
        Object.keys(D.cells).forEach(function (k) {
          var p = k.split(','), x = p[0], y = p[1];
          D.cells[k].forEach(function (i) {
            n++;
            var r = D.rows[i];
            if (r[3] !== x + '/' + D.n_reference ||
                r[4] !== y + '/' + D.n_comparison) bad.push(k + ':' + r[0]);
          });
        });
        return {bad: bad.slice(0, 5), n: n};""")
    assert bad["bad"] == [], bad["bad"]
    assert bad["n"] == 3582, f"cells cover {bad['n']} assignments, expected 3582"


def test_search_and_sort_keep_the_selection_honest(driver, expected):
    click_cell(driver, 5, 0)
    target = rows(driver)[0][0]
    driver.execute_script(
        "var b=document.getElementById('d-search');b.value=arguments[0];"
        "b.dispatchEvent(new Event('input'));", target)
    got = rows(driver)
    assert all(target in r[0] or target in r[1] or target in r[2] for r in got)
    driver.execute_script(
        "var b=document.getElementById('d-search');b.value='';"
        "b.dispatchEvent(new Event('input'));")
    n = len(expected[(expected.detected_reference == 5)
                     & (expected.detected_comparison == 0)])
    assert len(rows(driver)) == n, "clearing the search did not restore the cell"
    driver.execute_script(
        "document.querySelectorAll('#d-table thead th')[0].click();")
    after = rows(driver)
    assert len(after) == n, "sorting changed how many proteins are shown"
    assert [r[0] for r in after] == sorted(r[0] for r in after), "sort did not sort"


def test_csv_export_carries_the_selected_proteins_and_their_real_values(driver,
                                                                        expected):
    click_cell(driver, 5, 0)
    text = driver.execute_script("""
        var cap = null, RealBlob = window.Blob;
        window.Blob = function (p, o) { cap = p.join(''); return new RealBlob(p, o); };
        var rc = HTMLAnchorElement.prototype.click;
        HTMLAnchorElement.prototype.click = function () {};
        document.getElementById('d-csv').click();
        HTMLAnchorElement.prototype.click = rc; window.Blob = RealBlob;
        return cap;""")
    assert text, "the CSV button produced nothing"
    got = list(csv.reader(io.StringIO(text)))
    want = expected[(expected.detected_reference == 5)
                    & (expected.detected_comparison == 0)]
    assert got[0][0] == "Protein"
    assert len(got) == len(want) + 1, f"{len(got) - 1} data rows for {len(want)}"
    assert {r[0] for r in got[1:]} == set(want.protein_id)
    body = "\n".join(",".join(r) for r in got[1:])
    assert "Not detected" in body, "an unmeasured intensity was exported as a number"
    assert not any(c == "0" for r in got[1:] for c in r[5:15]), \
        "an intensity column exported a literal zero"
