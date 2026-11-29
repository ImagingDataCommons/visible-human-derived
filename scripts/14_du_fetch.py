"""Fetch the files used from the University of Denver Visible Human musculoskeletal
dataset (Andreassen et al. 2023, https://doi.org/10.56902/COB.vh.2022.0, CC BY 4.0).

digitalcommons.du.edu serves each package as one zip (2.7-3.4 GB for the Slicer
segmentations) behind a Cloudflare browser check, which curl does not pass. This
script drives a visible (headed) Google Chrome with Playwright, and reads only the
needed zip members with HTTP Range requests made from inside the page: the zip
central directory first, then each member's compressed bytes, inflated locally.
About 120 MB is transferred for the labels; --scan adds the aligned cryosection volume
the labels were drawn on and DU's Slicer scene for it (another 1.6 GB). The server answers HTTP 429 when requests
come too fast, so requests are paced and retried.

Output: <out>/<F|M>/<path inside the zip>, e.g.
  F/Original Segmentation Masks and Aligned Scans-Slicer/Combined/VHF_Left_Segmentation.seg.nrrd

With --list it downloads no members: it reads each package's link text on the item page and its zip
central directory, and writes <out>/packages_<F|M>.txt (members per folder, with sizes, and the
first and last members of each folder).

Needs `pip install playwright` and Google Chrome; a Chrome window opens while it runs."""
import asyncio
import base64
import os
import re
import struct
import sys
import zlib

from playwright.async_api import async_playwright

out = sys.argv[1]   # usage: 14_du_fetch.py <out> [--scan]
ARTICLE = {"F": (1, 1001), "M": (2, 1000)}   # digitalcommons.du.edu/visiblehuman/<n>, article id
SLICER = "Original Segmentation Masks and Aligned Scans-Slicer"
# (subject, package index on the item page, member regex)
WANT = [
    ("F", 8, rf"^{SLICER}/(README\.txt|Combined/VHF_(Left_Segmentation|Right_Segmentation|Both_Segmentation|Total)\.seg\.nrrd|Combined/VHF_Total-label_ColorTable\.ctbl)$"),
    ("F", 1, r"^Aligned CT-DICOM/(README\.txt|VHF_FullBody_CT(0000|1726)\.dcm)$"),
    ("M", 5, rf"^{SLICER}/(README\.txt|Full/VHM_(Left_Segmentation|Right_Segmentation|Both_Segmentation|Full_Segmentation)\.seg\.nrrd)$"),
    ("M", 1, r"^Aligned CT-DICOM/(README\.txt|VHM_FullBody_CT_(0000|1872)\.dcm)$"),
]
# with --scan: also the aligned cryosection volume the labels were drawn on (0.7 / 0.9 GB), and the
# rest of DU's own Slicer scene for it (the scan is repeated in the Left and Right folders; not fetched)
if "--get" in sys.argv:   # --get <F|M> <package index> <member regex>: any other members
    i = sys.argv.index("--get")
    WANT = [(sys.argv[i + 1], int(sys.argv[i + 2]), sys.argv[i + 3])]
if "--scan" in sys.argv:
    WANT += [
        ("F", 8, rf"^{SLICER}/Combined/(VHF_combined_Full_VHF_Scan\.nrrd|VHF_Full\.mrml|VHF_Both_Segmentation-label_ColorTable\.ctbl)$"),
        ("M", 5, rf"^{SLICER}/Full/(VHM_Full_FULL_VHM_Scan\.nrrd|VHM_FULL\.mrml|VolumeProperty\.vp|"
                 r"VHM_(Full|Right)_Segmentation-label(_1)?_ColorTable\.ctbl)$"),
    ]
JS_RANGE = """async ([u, a, b]) => {
  const r = await fetch(u, {headers: {Range: `bytes=${a}-${b}`}});
  const h = r.headers.get('content-range') || '';
  const buf = new Uint8Array(await r.arrayBuffer()); let s = '';
  for (let i = 0; i < buf.length; i += 32768) s += String.fromCharCode.apply(null, buf.subarray(i, i + 32768));
  return {status: r.status, range: h, b64: btoa(s)}; }"""


def url(s, n):
    return (f"https://digitalcommons.du.edu/cgi/viewcontent.cgi?filename={n}"
            f"&article={ARTICLE[s][1]}&context=visiblehuman&type=additional")


async def rng(page, u, a, b):
    """Bytes a..b (inclusive) of u, and the total size from Content-Range."""
    for attempt in range(10):
        r = await page.evaluate(JS_RANGE, [u, a, b])
        if r["status"] == 206:
            await page.wait_for_timeout(1500)
            return base64.b64decode(r["b64"]), int(r["range"].split("/")[-1])
        print(f"  HTTP {r['status']}, waiting {60 * (attempt + 1)} s", flush=True)
        await page.wait_for_timeout(60000 * (attempt + 1))
    raise RuntimeError(f"no range response from {u}")


def members(cdir):
    """(name, uncompressed size, compressed size, local header offset) from a central directory."""
    k = 0
    while cdir[k:k + 4] == b"PK\x01\x02":
        csz, usz = struct.unpack("<II", cdir[k + 20:k + 28])
        fl, el, cl = struct.unpack("<HHH", cdir[k + 28:k + 34])
        lho = struct.unpack("<I", cdir[k + 42:k + 46])[0]
        name = cdir[k + 46:k + 46 + fl].decode()
        ex, q = cdir[k + 46 + fl:k + 46 + fl + el], 0
        while q < len(ex):                       # zip64 extra field
            hid, hl = struct.unpack("<HH", ex[q:q + 4])
            if hid == 1:
                vals = list(struct.unpack("<" + "Q" * (hl // 8), ex[q + 4:q + 4 + hl // 8 * 8]))
                usz = vals.pop(0) if usz == 0xFFFFFFFF else usz
                csz = vals.pop(0) if csz == 0xFFFFFFFF else csz
                lho = vals.pop(0) if lho == 0xFFFFFFFF else lho
            q += 4 + hl
        yield name, usz, csz, lho
        k += 46 + fl + el + cl


async def central_directory(page, u):
    """The zip central directory of u, and the zip size."""
    _, size = await rng(page, u, 0, 0)
    tail, _ = await rng(page, u, max(0, size - 65600), size - 1)
    i = tail.rfind(b"PK\x05\x06")
    cdoff = struct.unpack("<I", tail[i + 16:i + 20])[0]
    if cdoff == 0xFFFFFFFF:
        j = tail.rfind(b"PK\x06\x06")
        cdoff = struct.unpack("<Q", tail[j + 48:j + 56])[0]
    cdir, _ = await rng(page, u, cdoff, size - 1)
    return cdir, size


async def main():
    async with async_playwright() as p:
        browser = await p.chromium.launch(channel="chrome", headless=False,
                                          args=["--disable-blink-features=AutomationControlled"],
                                          ignore_default_args=["--enable-automation"])
        page = await (await browser.new_context(accept_downloads=True)).new_page()
        # pass the check once on the download endpoint (the 55 KB metadata zip), then stay on the site
        await page.goto("https://digitalcommons.du.edu/visiblehuman/1/", wait_until="domcontentloaded")
        async with page.expect_download(timeout=90000) as dl:
            try:
                await page.goto(url("F", 11))
            except Exception:
                pass
        await (await dl.value).cancel()
        await page.goto("https://digitalcommons.du.edu/visiblehuman/1/", wait_until="domcontentloaded")

        if "--list" in sys.argv:
            for s, (item, _) in ARTICLE.items():
                await page.goto(f"https://digitalcommons.du.edu/visiblehuman/{item}/", wait_until="domcontentloaded")
                links = await page.eval_on_selector_all(
                    'a[href*="type=additional"]', "els => els.map(e => [e.href, e.textContent.trim()])")
                lines = []
                for href, text in links:
                    n = int(re.search(r"filename=(\d+)", href).group(1))
                    cdir, size = await central_directory(page, url(s, n))
                    mem = [m for m in members(cdir) if not m[0].endswith("/")]
                    lines.append(f"== package {n}: {text!r}, {size / 1e9:.2f} GB, {len(mem)} members")
                    print(s, lines[-1], flush=True)
                    folders = {}
                    for name, usz, csz, lho in mem:
                        folders.setdefault(os.path.dirname(name), []).append((name, usz))
                    for d, fs in sorted(folders.items()):
                        lines.append(f"   {d or '.'}: {len(fs)} files, {sum(z for _, z in fs) / 1e6:.1f} MB")
                        for name, usz in (fs if len(fs) <= 6 else fs[:3] + [("...", 0)] + fs[-2:]):
                            lines.append(f"      {os.path.basename(name)}  {usz}")
                with open(os.path.join(out, f"packages_{s}.txt"), "w") as f:
                    f.write("\n".join(lines) + "\n")
                print("\n".join(lines), flush=True)
            await browser.close()
            return

        for s, n, pattern in WANT:
            u = url(s, n)
            cdir, size = await central_directory(page, u)
            for name, usz, csz, lho in members(cdir):
                if name.endswith("/") or not re.search(pattern, name):
                    continue
                dst = os.path.join(out, s, name)
                if os.path.exists(dst) and os.path.getsize(dst) == usz:
                    print("have", dst, flush=True)
                    continue
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                lh, _ = await rng(page, u, lho, lho + 30 + 1023)
                method = struct.unpack("<H", lh[8:10])[0]
                fl, el = struct.unpack("<HH", lh[26:30])
                a, got = lho + 30 + fl + el, 0
                dec = zlib.decompressobj(-15) if method == 8 else None
                with open(dst + ".part", "wb") as f:
                    while got < csz:
                        chunk, _ = await rng(page, u, a + got, a + min(csz, got + (24 << 20)) - 1)
                        got += len(chunk)
                        f.write(dec.decompress(chunk) if dec else chunk)
                    if dec:
                        f.write(dec.flush())
                assert os.path.getsize(dst + ".part") == usz, dst
                os.replace(dst + ".part", dst)
                print(f"{dst}: {usz} bytes", flush=True)
        await browser.close()


asyncio.run(main())
