"""Run with Playwright installed; optionally set CHROME_BIN to a local Chromium."""
from hashlib import sha256
from html.parser import HTMLParser
import os
from pathlib import Path
from urllib.parse import urlsplit

from playwright.sync_api import sync_playwright

HERE = Path(__file__).resolve().parent


class Assets(HTMLParser):
    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        url = attrs.get("src") if tag == "script" else attrs.get("href") if tag == "link" else None
        if url and urlsplit(url).path.endswith((".css", ".js")):
            path = urlsplit(url)
            digest = sha256((HERE / path.path).read_bytes()).hexdigest()[:12]
            assert path.query == f"v={digest}", f"Refresh {url} with export_data.py"


def simulate_visibility(page, hidden):
    page.evaluate("""value => {
        Object.defineProperty(document, "hidden", {value, configurable: true});
        document.dispatchEvent(new Event("visibilitychange"));
    }""", hidden)


def test_playback():
    Assets().feed((HERE / "index.html").read_text())
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=os.environ.get("CHROME_BIN"))
        try:
            page = browser.new_page()
            errors = []
            page.on("pageerror", lambda err: errors.append(str(err)))
            # A returning visitor can still have the old, unversioned data URL cached.
            page.route("**/simulator/data.js", lambda route: route.fulfill(
                content_type="text/javascript", body="const generators = {};"))
            page.goto((HERE / "index.html").as_uri()+"?play=1&lang=ko")
            page.wait_for_function("Number(document.querySelector('#scrub').value) >= 2")
            simulate_visibility(page, True)
            paused = int(page.locator("#scrub").input_value())
            page.wait_for_timeout(160)
            assert int(page.locator("#scrub").input_value()) == paused
            simulate_visibility(page, False)
            page.wait_for_function("s => Number(document.querySelector('#scrub').value) > s", arg=paused)
            page.locator("#play").click()
            simulate_visibility(page, True)
            simulate_visibility(page, False)
            assert page.locator("#play").get_attribute("aria-pressed") == "false"

            page.locator("#modes button").first.click()
            rate = page.locator("#selectionLoss")
            assert rate.inner_text() == "300%"
            page.get_by_role("button", name="입자 7", exact=True).click()
            assert rate.inner_text() == "0%"
            page.get_by_role("button", name="입자 7", exact=True).click()
            page.locator("#scrub").fill("90")
            assert rate.inner_text() == page.locator("#liveLoss").inner_text() == "75%"
            assert "51.43%" in page.locator("#frameStats").inner_text()
            assert not errors, errors
        finally:
            browser.close()


if __name__ == "__main__":
    test_playback()
