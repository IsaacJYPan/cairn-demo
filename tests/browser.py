"""Run with a local server and Playwright Chromium. --live downloads R packages."""
import argparse
from playwright.sync_api import sync_playwright

parser = argparse.ArgumentParser()
parser.add_argument("--live", action="store_true")
parser.add_argument("--url", default="http://localhost:3000")
parser.add_argument("--chromium", help="Optional system Chromium executable")
args = parser.parse_args()

with sync_playwright() as pw:
    browser = pw.chromium.launch(executable_path=args.chromium)
    page = browser.new_page()
    errors = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.goto(args.url.rstrip("/") + ("/?compute=browser" if args.live else "/"))
    page.wait_for_selector(".preview")
    assert "2,638" in page.locator(".preview").inner_text()
    chart = page.locator("#charts")
    assert chart.evaluate("el => el.data[0].y.length") == 2700
    page.get_by_label("Fit to 95% + thresholds").click()
    assert chart.evaluate("el => el._fullLayout.yaxis.range[1] >= Math.max(...el.data[0].y)")
    page.get_by_label("Show cells").click()
    assert chart.evaluate("el => el.data.length === 1")
    for label in ("Detected genes", "RNA counts", "Compare two measures"):
        page.get_by_role("button", name=label, exact=True).click()
        assert chart.evaluate("el => el.data[0].y.length") == 2700
    page.get_by_label("X axis").select_option("nFeature_RNA")
    assert chart.evaluate("el => el.layout.xaxis.title.text") == "Genes detected"
    page.get_by_role("button", name="Mitochondrial RNA", exact=True).click()
    for step in range(3):
        page.click("button[type=submit]")
        page.wait_for_function(
            """() => document.querySelector("#message").textContent.endsWith("complete.")
            || document.querySelector("#message.error")""",
            timeout=600000 if args.live else 30000,
        )
        status = page.locator("#message").inner_text()
        assert status.endswith("complete."), status
        print(status, flush=True)
        if step < 2:
            page.click("#next")
    assert "2,638" in page.locator("#stats").inner_text()
    page.get_by_text("MS4A1", exact=True).click()
    assert page.locator("table tr").count() > 1
    page.click("#next")
    page.wait_for_selector("#apply")
    marker=page.locator("#marker-list tbody button").first
    marker_name=marker.inner_text()
    marker.click()
    page.wait_for_selector(".genes")
    assert marker_name in page.inner_text(".heading")
    page.click("#next")
    page.get_by_label("Label for cluster 0",exact=True).fill("Review group")
    page.click("#apply")
    assert "Review group" in page.inner_text("#output")
    page.click("#next")
    with page.expect_download() as download:
        page.click("#download")
    assert len(download.value.path().read_text().splitlines()) == 2639
    page.click("#reset")
    page.wait_for_selector(".preview")
    page.set_viewport_size({"width": 375, "height": 810})
    page.wait_for_timeout(500)
    assert page.evaluate("document.body.scrollWidth <= innerWidth")
    assert not errors, errors
    browser.close()
