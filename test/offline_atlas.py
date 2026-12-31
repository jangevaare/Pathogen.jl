"""Exercise every activity without a Julia server or an internet connection."""
from pathlib import Path
import argparse
from playwright.sync_api import sync_playwright

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("atlas", nargs="?", type=Path, default=Path("docs/build/atlas.html"))
options = parser.parse_args()
with sync_playwright() as playwright:
    browser = playwright.chromium.launch()
    page = browser.new_page(offline=True, viewport={"width": 1000, "height": 700})
    errors, requests = [], []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.on("request", lambda request: requests.append(request.url))
    page.goto(options.atlas.resolve().as_uri())
    lessons = page.locator("[data-lesson]")
    assert lessons.count() == 30
    assert page.evaluate("Object.keys(window.PathogenFigures.paths.moves).length") == 14
    assert page.evaluate("Object.keys(window.PathogenFigures.plans).length") == 60
    for index, lesson in enumerate(lessons.all()):
        page.locator('select[data-part="lesson"]').select_option(str(index))
        lesson.wait_for(state="visible", timeout=5000)
        activity = lesson.locator(".pg-lab")
        assert activity.get_attribute("data-ready") == "true"
        assert activity.inner_text().strip()
        # Several diagrams only add their proposal, sample or visit marks
        # after advancing. Exercise the whole sequence in the offline copy.
        steps = activity.locator(".pg-dot").count()
        for step in range(1, steps):
            activity.locator('button[data-part="next"]').click()
            assert activity.locator(".pg-dot.now").count() == step + 1
        if activity.get_attribute("data-activity") in ("status", "sources", "contacts"):
            assert activity.locator("svg circle").count() >= 3
        if activity.get_attribute("data-activity") == "coverage":
            def choose(field, value):
                activity.locator(f'input[data-part="{field}"]').evaluate(
                    "(el, v) => { el.value = v; el.dispatchEvent(new Event('input', {bubbles:true})) }", value)
            choose("hidden", 5)
            choose("per", 3)
            choose("cursor", 2)
            fraction = activity.locator('[data-part="values"]')
            assert "84.0%" in fraction.inner_text()
            choose("per", 6)
            assert "100.0%" in fraction.inner_text()
            choose("cursor", 0)
            assert "100.0%" not in fraction.inner_text()
    assert not errors, errors
    assert not [url for url in requests if url.startswith(("http:", "https:"))], requests
    browser.close()
    print("All 30 lessons opened offline. The atlas contains 14 moves and 60 compatible plans.")
