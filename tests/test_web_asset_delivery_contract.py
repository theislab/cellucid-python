from __future__ import annotations

import hashlib
import http.client
import io
import json
import socket
from pathlib import Path
from unittest import mock

import pytest
from _web_root import assert_shared_file

#: Which answers carry the isolation headers, shared byte for byte with
#: cellucid-r, whose server answers the same requests the same way.
ISOLATION_CONFORMANCE = json.loads(
    (Path(__file__).parent / "fixtures" / "isolation_headers_conformance.json").read_text(encoding="utf-8")
)


def _asset_payloads(build_id: str) -> dict[str, tuple[bytes, str]]:
    return {
        "assets/css/main.css": (
            b"body { color: #123456; }\n",
            "text/css; charset=utf-8",
        ),
        "assets/js/app.js": (
            # Changed by every build, as a real build changes some files.
            f"export const build = {build_id!r};\n".encode(),
            "application/javascript; charset=utf-8",
        ),
        "index.html": (
            (
                "<!doctype html><html><head>"
                f'<meta name="cellucid-web-build-id" content="{build_id}">'
                "</head><body></body></html>"
            ).encode(),
            "text/html; charset=utf-8",
        ),
    }


def _inventory_payload(
    build_id: str,
    assets: dict[str, tuple[bytes, str]],
    pages_without_isolation_headers: tuple[str, ...] = (),
) -> bytes:
    return json.dumps(
        {
            "version": 1,
            "build_id": build_id,
            "pages_without_isolation_headers": sorted(pages_without_isolation_headers),
            "assets": [
                {
                    "path": path,
                    "sha256": hashlib.sha256(payload).hexdigest(),
                    "bytes": len(payload),
                    "content_type": content_type,
                }
                for path, (payload, content_type) in sorted(assets.items())
            ],
        },
        separators=(",", ":"),
    ).encode()


def _install_fetch_fixture(
    monkeypatch,
    *,
    build_id: str,
    assets: dict[str, tuple[bytes, str]],
    corrupt_path: str | None = None,
    served_content_types: dict[str, str] | None = None,
    pages_without_isolation_headers: tuple[str, ...] = (),
) -> list[str]:
    from cellucid import web_cache

    inventory = _inventory_payload(build_id, assets, pages_without_isolation_headers)
    calls: list[str] = []

    def fetch(
        *,
        source_url: str,
        asset_path: str,
        timeout: float,
    ):
        assert source_url == "https://viewer.example"
        assert timeout > 0
        calls.append(asset_path)
        if asset_path == web_cache.WEB_ASSET_INVENTORY_FILENAME:
            return web_cache.FetchedWebResponse(
                data=inventory,
                content_type="application/json; charset=utf-8",
                content_length=len(inventory),
            )
        payload, content_type = assets[asset_path]
        if asset_path == corrupt_path:
            payload += b"corrupt"
        if served_content_types is not None:
            # Let a test model a source whose header differs from the header the
            # inventory declares, which is what a real host does.
            content_type = served_content_types.get(asset_path, content_type)
        return web_cache.FetchedWebResponse(
            data=payload,
            content_type=content_type,
            content_length=len(payload),
        )

    monkeypatch.setattr(web_cache, "_fetch_web_response", fetch)
    return calls


def _established(kwargs: dict, unreachable: str | None = None):
    """What ensure_web_ui_cached returns, for a stub of it."""
    from cellucid import web_cache

    return web_cache.WebCachePrefetchSummary(
        cache_dir=Path(kwargs["cache_dir"]), source_url=kwargs["source_url"], build_id="build-1",
        downloaded_files=0, downloaded_bytes=0, skipped_files=3, unreachable=unreachable,
    )


def _cache_snapshot(cache_dir: Path) -> dict[str, bytes]:
    return {
        path.relative_to(cache_dir).as_posix(): path.read_bytes()
        for path in cache_dir.rglob("*")
        if path.is_file()
    }


def _anndata_server(**kwargs: object):
    import anndata as ad
    import numpy as np
    import pandas as pd

    from cellucid.anndata_server import AnnDataServer

    adata = ad.AnnData(
        X=np.ones((2, 1), dtype=np.float32),
        obs=pd.DataFrame(index=["cell-1", "cell-2"]),
        var=pd.DataFrame(index=["gene-1"]),
        obsm={"X_umap": np.zeros((2, 2), dtype=np.float32)},
    )
    return AnnDataServer(
        adata,
        dataset_name="Web assets",
        dataset_id="web-assets",
        port=0,
        **kwargs,
    )


@pytest.mark.parametrize(
    "payload",
    [
        b"<!doctype html><html><head></head></html>",
        (
            b'<meta name="cellucid-web-build-id" content="one">'
            b'<meta name="cellucid-web-build-id" content="two">'
        ),
        b'<!-- <meta name="cellucid-web-build-id" content="commented"> -->',
    ],
)
def test_index_requires_one_real_build_meta_element(payload: bytes) -> None:
    from cellucid._server_base import _extract_web_build_id

    with pytest.raises(ValueError, match="exactly one"):
        _extract_web_build_id(payload)


def _with_page(value: dict, **page: object) -> dict:
    """``value`` with one more HTML asset, ``assets/page.html`` unless ``page`` says otherwise."""
    asset = {**value["assets"][0], "path": "assets/page.html", "content_type": "text/html; charset=utf-8", **page}
    return {**value, "assets": sorted([*value["assets"], asset], key=lambda entry: entry["path"])}


@pytest.mark.parametrize(
    "mutate",
    [
        lambda value: {**value, "unexpected": True},
        lambda value: {key: item for key, item in value.items() if key != "version"},
        # The pages served without the isolation headers: a sorted array of
        # the inventory's own HTML pages, and nothing else.
        lambda value: {key: item for key, item in value.items() if key != "pages_without_isolation_headers"},
        lambda value: {**value, "pages_without_isolation_headers": None},
        lambda value: {**value, "pages_without_isolation_headers": "index.html"},
        lambda value: {**value, "pages_without_isolation_headers": {"index.html": True}},
        lambda value: {**value, "pages_without_isolation_headers": [7]},
        lambda value: {**value, "pages_without_isolation_headers": ["/index.html"]},
        lambda value: {**value, "pages_without_isolation_headers": ["assets/auth/google.html"]},
        lambda value: {**value, "pages_without_isolation_headers": ["assets/js/app.js"]},
        lambda value: {**_with_page(value, path="assets/page.js"), "pages_without_isolation_headers": ["assets/page.js"]},
        lambda value: {
            **_with_page(value, content_type="text/javascript; charset=utf-8"),
            "pages_without_isolation_headers": ["assets/page.html"],
        },
        lambda value: {**_with_page(value), "pages_without_isolation_headers": ["index.html", "assets/page.html"]},
        lambda value: {**value, "pages_without_isolation_headers": ["index.html", "index.html"]},
        lambda value: {**value, "version": True},
        lambda value: {**value, "build_id": ""},
        lambda value: {**value, "assets": list(reversed(value["assets"]))},
        lambda value: {
            **value,
            "assets": [*value["assets"], dict(value["assets"][0])],
        },
        lambda value: {
            **value,
            "assets": [
                {**value["assets"][0], "path": "/assets/css/main.css"},
                *value["assets"][1:],
            ],
        },
        lambda value: {
            **value,
            "assets": [
                {**value["assets"][0], "path": "assets/../main.css"},
                *value["assets"][1:],
            ],
        },
        lambda value: {
            **value,
            "assets": [
                {**value["assets"][0], "sha256": "A" * 64},
                *value["assets"][1:],
            ],
        },
        lambda value: {
            **value,
            "assets": [
                {**value["assets"][0], "bytes": -1},
                *value["assets"][1:],
            ],
        },
        lambda value: {
            **value,
            "assets": [
                {**value["assets"][0], "content_type": "TEXT/CSS"},
                *value["assets"][1:],
            ],
        },
        lambda value: {
            **value,
            "assets": [
                asset for asset in value["assets"] if asset["path"] != "index.html"
            ],
        },
        lambda value: {
            **value,
            "assets": [
                {
                    **value["assets"][0],
                    "path": "cellucid-web-assets.json",
                },
                *value["assets"][1:],
            ],
        },
        lambda value: {
            **value,
            "assets": [
                {**value["assets"][0], "path": "assets/css/CON.css"},
                *value["assets"][1:],
            ],
        },
        lambda value: {
            **value,
            "assets": [
                {**value["assets"][0], "path": "assets/css/main:dark.css"},
                *value["assets"][1:],
            ],
        },
    ],
)
def test_inventory_parser_rejects_every_noncanonical_shape(mutate) -> None:
    from cellucid.web_cache import parse_web_asset_inventory

    assets = _asset_payloads("build-1")
    canonical = json.loads(_inventory_payload("build-1", assets))
    invalid = mutate(canonical)

    with pytest.raises((TypeError, ValueError)):
        parse_web_asset_inventory(
            json.dumps(invalid, separators=(",", ":")).encode(),
        )


def test_the_inventory_names_the_pages_served_without_the_isolation_headers() -> None:
    from cellucid.web_cache import parse_web_asset_inventory

    assets = _asset_payloads("build-1")
    assert parse_web_asset_inventory(_inventory_payload("build-1", assets)).pages_without_isolation_headers == ()
    assets["assets/auth/google.html"] = (b"<!doctype html>", "text/html; charset=utf-8")
    inventory = parse_web_asset_inventory(
        _inventory_payload("build-1", assets, ("index.html", "assets/auth/google.html"))
    )
    assert inventory.pages_without_isolation_headers == ("assets/auth/google.html", "index.html")


def test_force_refresh_downloads_one_complete_verified_generation(
    monkeypatch,
    tmp_path: Path,
) -> None:
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    calls = _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=assets,
    )

    summary = web_cache.ensure_web_ui_cached(
        cache_dir=tmp_path / "cache",
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )

    # The inventory comes first; the files it declares are then downloaded
    # several at once, so each is fetched exactly once in no stated order.
    assert calls[0] == "cellucid-web-assets.json"
    assert sorted(calls[1:]) == [
        "assets/css/main.css",
        "assets/js/app.js",
        "index.html",
    ]
    assert summary.build_id == "build-1"
    assert summary.downloaded_files == 3
    assert summary.downloaded_bytes == sum(len(payload) for payload, _ in assets.values())
    assert summary.skipped_files == 0
    assert not hasattr(summary, "errors")
    verified = web_cache.verify_web_ui_cache(
        tmp_path / "cache",
        expected_source_url="https://viewer.example",
    )
    assert verified.build_id == "build-1"
    for path, (payload, _content_type) in assets.items():
        assert (tmp_path / "cache" / path).read_bytes() == payload


def test_prefetch_accepts_a_source_that_omits_the_charset_parameter(
    monkeypatch,
    tmp_path: Path,
) -> None:
    """A host may format its own Content-Type differently than we serve it.

    GitHub Pages serves ``.xml`` as ``application/xml`` while the inventory
    declares ``application/xml; charset=utf-8`` -- the header this package sends
    when it later serves the asset. Requiring the two to be equal made every
    viewer-startup path fail against the real deployment.
    """
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    assets["browserconfig.xml"] = (
        b"<?xml version='1.0'?><browserconfig/>\n",
        "application/xml; charset=utf-8",
    )
    served = {"browserconfig.xml": "application/xml"}
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=assets,
        served_content_types=served,
    )

    web_cache.ensure_web_ui_cached(
        cache_dir=tmp_path / "cache",
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )

    payload, declared = assets["browserconfig.xml"]
    assert (tmp_path / "cache" / "browserconfig.xml").read_bytes() == payload
    # The asset is still served with the inventory's own header, not the
    # source's, so relaxing the fetch check does not change delivery.
    _data, content_type = web_cache.read_cached_web_asset(
        tmp_path / "cache",
        "browserconfig.xml",
    )
    assert content_type == declared


def test_prefetch_accepts_javascript_by_any_of_its_names(
    monkeypatch,
    tmp_path: Path,
) -> None:
    """A host may name JavaScript ``text/javascript`` (RFC 9239) while the
    inventory says ``application/javascript``, as Node's and Python's own
    servers do; both are the same kind of file."""
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    scripts = [path for path, (_payload, kind) in assets.items() if kind.startswith("application/javascript")]
    assert scripts
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=assets,
        served_content_types={path: "text/javascript; charset=utf-8" for path in scripts},
    )

    web_cache.ensure_web_ui_cached(
        cache_dir=tmp_path / "cache",
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )
    for path in scripts:
        assert (tmp_path / "cache" / path).read_bytes() == assets[path][0]


def test_prefetch_still_rejects_a_genuinely_different_media_type(
    monkeypatch,
    tmp_path: Path,
) -> None:
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    assets["browserconfig.xml"] = (
        b"<?xml version='1.0'?><browserconfig/>\n",
        "application/xml; charset=utf-8",
    )
    # A captive portal or error page served with HTTP 200 in place of the asset.
    served = {"browserconfig.xml": "text/html; charset=utf-8"}
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=assets,
        served_content_types=served,
    )

    with pytest.raises(ValueError, match="response media type"):
        web_cache.ensure_web_ui_cached(
            cache_dir=tmp_path / "cache",
            source_url="https://viewer.example",
            force=True,
            show_progress=False,
        )


def test_prefetch_rejects_internally_inconsistent_inventory_http_metadata(
    monkeypatch,
    tmp_path: Path,
) -> None:
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    inventory = _inventory_payload("build-1", assets)

    monkeypatch.setattr(
        web_cache,
        "_fetch_web_response",
        mock.Mock(
            return_value=web_cache.FetchedWebResponse(
                data=inventory,
                content_type="application/json; charset=utf-8",
                content_length=len(inventory) + 1,
            )
        ),
    )

    # A source that answers inconsistently cannot be read: with nothing cached
    # the error names both, and how to get the app.
    with pytest.raises(RuntimeError, match="could not be downloaded from .*(body length|Content-Length).*no copy of it is cached"):
        web_cache.ensure_web_ui_cached(
            cache_dir=tmp_path / "cache",
            source_url="https://viewer.example",
            force=True,
            show_progress=False,
        )
    assert not (tmp_path / "cache").exists()


def test_complete_source_bound_cache_is_verified_without_network(
    monkeypatch,
    tmp_path: Path,
) -> None:
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=assets,
    )
    cache_dir = tmp_path / "cache"
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir,
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )

    fetch = mock.Mock(side_effect=AssertionError("cache-only mode used the network"))
    monkeypatch.setattr(
        web_cache,
        "_fetch_web_response",
        fetch,
    )
    summary = web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir,
        source_url="https://viewer.example",
        force=False,
        show_progress=False,
    )

    fetch.assert_not_called()
    assert summary.build_id == "build-1"
    assert summary.downloaded_files == 0
    assert summary.downloaded_bytes == 0
    assert summary.skipped_files == 3


@pytest.mark.parametrize("cache_state", ["missing", "empty"])
def test_cache_only_mode_rejects_missing_or_empty_cache_without_network(
    monkeypatch,
    tmp_path: Path,
    cache_state: str,
) -> None:
    from cellucid import web_cache

    cache_dir = tmp_path / "cache"
    if cache_state == "empty":
        cache_dir.mkdir()
    fetch = mock.Mock(side_effect=AssertionError("cache-only mode used the network"))
    monkeypatch.setattr(web_cache, "_fetch_web_response", fetch)

    with pytest.raises(ValueError, match="does not exist|source control is missing"):
        web_cache.ensure_web_ui_cached(
            cache_dir=cache_dir,
            source_url="https://viewer.example",
            force=False,
            show_progress=False,
        )

    fetch.assert_not_called()
    if cache_state == "missing":
        assert not cache_dir.exists()
    else:
        assert list(cache_dir.iterdir()) == []


def test_cache_only_mode_rejects_corrupt_cache_without_network_or_mutation(
    monkeypatch,
    tmp_path: Path,
) -> None:
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=assets,
    )
    cache_dir = tmp_path / "cache"
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir,
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )
    (cache_dir / "assets" / "js" / "app.js").write_bytes(b"corrupt")
    before = _cache_snapshot(cache_dir)
    fetch = mock.Mock(side_effect=AssertionError("cache-only mode used the network"))
    monkeypatch.setattr(web_cache, "_fetch_web_response", fetch)

    with pytest.raises(ValueError, match="sha256|byte length"):
        web_cache.ensure_web_ui_cached(
            cache_dir=cache_dir,
            source_url="https://viewer.example",
            force=False,
            show_progress=False,
        )

    fetch.assert_not_called()
    assert _cache_snapshot(cache_dir) == before


def test_cache_only_mode_rejects_source_mismatch_without_network_or_mutation(
    monkeypatch,
    tmp_path: Path,
) -> None:
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=assets,
    )
    cache_dir = tmp_path / "cache"
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir,
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )
    before = _cache_snapshot(cache_dir)
    fetch = mock.Mock(side_effect=AssertionError("cache-only mode used the network"))
    monkeypatch.setattr(web_cache, "_fetch_web_response", fetch)

    with pytest.raises(ValueError, match="Web cache source.*expected"):
        web_cache.ensure_web_ui_cached(
            cache_dir=cache_dir,
            source_url="https://other-viewer.example",
            force=False,
            show_progress=False,
        )

    fetch.assert_not_called()
    assert _cache_snapshot(cache_dir) == before


def test_failed_generation_never_replaces_the_last_complete_cache(
    monkeypatch,
    tmp_path: Path,
) -> None:
    from cellucid import web_cache

    cache_dir = tmp_path / "cache"
    old_assets = _asset_payloads("build-1")
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=old_assets,
    )
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir,
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )
    before = _cache_snapshot(cache_dir)

    new_assets = _asset_payloads("build-2")
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-2",
        assets=new_assets,
        corrupt_path="assets/js/app.js",
    )
    with pytest.raises(ValueError, match="sha256|byte length"):
        web_cache.ensure_web_ui_cached(
            cache_dir=cache_dir,
            source_url="https://viewer.example",
            force=True,
            show_progress=False,
        )

    assert _cache_snapshot(cache_dir) == before
    assert web_cache.verify_web_ui_cache(cache_dir).build_id == "build-1"


@pytest.mark.parametrize(
    ("failure_asset", "expected_attempts"),
    [
        (
            "cellucid-web-assets.json",
            ["cellucid-web-assets.json"],
        ),
        (
            # The unchanged stylesheet is copied from the cache, never asked for.
            "assets/js/app.js",
            ["cellucid-web-assets.json", "assets/js/app.js"],
        ),
    ],
)
def test_force_refresh_network_failure_keeps_the_prior_generation(
    monkeypatch,
    tmp_path: Path,
    failure_asset: str,
    expected_attempts: list[str],
) -> None:
    from cellucid import web_cache

    cache_dir = tmp_path / "cache"
    old_assets = _asset_payloads("build-1")
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=old_assets,
    )
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir,
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )
    before = _cache_snapshot(cache_dir)

    new_assets = _asset_payloads("build-2")
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-2",
        assets=new_assets,
    )
    successful_fetch = web_cache._fetch_web_response
    attempts: list[str] = []

    def fail_selected_request(
        *,
        source_url: str,
        asset_path: str,
        timeout: float,
    ):
        attempts.append(asset_path)
        if asset_path == failure_asset:
            raise ConnectionError("refresh network failure")
        return successful_fetch(
            source_url=source_url,
            asset_path=asset_path,
            timeout=timeout,
        )

    monkeypatch.setattr(web_cache, "_fetch_web_response", fail_selected_request)

    if failure_asset == web_cache.WEB_ASSET_INVENTORY_FILENAME:
        # The source cannot be read at all: the verified cache is that build
        # exactly and is served offline, as the R package serves it.
        summary = web_cache.ensure_web_ui_cached(
            cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False
        )
        assert (summary.build_id, summary.downloaded_files, summary.unreachable) == ("build-1", 0, "refresh network failure")
    else:
        # A download that fails part way stops the start; the cache stays whole.
        with pytest.raises(ConnectionError, match="refresh network failure"):
            web_cache.ensure_web_ui_cached(
                cache_dir=cache_dir,
                source_url="https://viewer.example",
                force=True,
                show_progress=False,
            )

    # Downloads run several at once: index.html may or may not have been asked
    # for before the failure stopped the rest.
    assert [path for path in attempts if path != "index.html"] == expected_attempts
    assert _cache_snapshot(cache_dir) == before
    assert web_cache.verify_web_ui_cache(cache_dir).build_id == "build-1"
    assert list(tmp_path.glob(".cache.staging-*")) == []


def test_cached_corruption_is_rejected_and_never_fetched_on_request(
    monkeypatch,
    tmp_path: Path,
) -> None:
    from cellucid import web_cache
    from cellucid._server_base import CORSMixin

    assets = _asset_payloads("build-1")
    # The WebAssembly decoders: compileStreaming needs exactly this type.
    assets["assets/wasm/codecs.wasm"] = (b"\x00asm\x01\x00\x00\x00", "application/wasm")
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=assets,
    )
    cache_dir = tmp_path / "cache"
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir,
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )

    class Handler(CORSMixin):
        def __init__(self) -> None:
            self.serve_web_ui = True
            self.web_cache_dir = cache_dir
            self.status: int | None = None
            self.headers: dict[str, str] = {}
            self.writer = io.BytesIO()

        def send_response(self, code, message=None) -> None:
            del message
            self.status = int(code)

        def send_header(self, keyword: str, value: object) -> None:
            self.headers[keyword] = str(value)

        def end_headers(self) -> None:
            return None

        def _response_writer(self):
            return self.writer

    with mock.patch(
        "urllib.request.urlopen",
        side_effect=AssertionError("request-time network access"),
    ):
        handler = Handler()
        assert handler.handle_web_asset_get("/assets/js/app.js") is True
        assert handler.status == 200
        assert handler.headers["Content-Type"] == "application/javascript; charset=utf-8"
        assert handler.writer.getvalue() == assets["assets/js/app.js"][0]

        wasm = Handler()
        assert wasm.handle_web_asset_get("/assets/wasm/codecs.wasm") is True
        assert wasm.headers["Content-Type"] == "application/wasm"
        assert wasm.writer.getvalue() == assets["assets/wasm/codecs.wasm"][0]

        (cache_dir / "assets" / "js" / "app.js").write_bytes(b"changed")
        with pytest.raises(ValueError, match="sha256|byte length"):
            Handler().handle_web_asset_get("/assets/js/app.js")

        assert Handler().handle_web_asset_get("/cellucid-web-assets.json") is False


def test_cache_verification_rejects_symlinked_asset(
    monkeypatch,
    tmp_path: Path,
) -> None:
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=assets,
    )
    cache_dir = tmp_path / "cache"
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir,
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )

    asset_path = cache_dir / "assets" / "js" / "app.js"
    outside = tmp_path / "outside.js"
    outside.write_bytes(asset_path.read_bytes())
    asset_path.unlink()
    try:
        asset_path.symlink_to(outside)
    except OSError as error:
        pytest.skip(f"Symlinks are unavailable on this platform: {error}")

    with pytest.raises(ValueError, match="symbolic link"):
        web_cache.verify_web_ui_cache(cache_dir)


def test_source_url_must_already_be_canonical(tmp_path: Path) -> None:
    from cellucid.web_cache import ensure_web_ui_cached

    with pytest.raises(ValueError, match="source_url"):
        ensure_web_ui_cached(
            cache_dir=tmp_path / "cache",
            source_url="https://viewer.example/",
            show_progress=False,
        )


@pytest.mark.parametrize(
    "source_url",
    [
        "http://viewer.example",
        "http://viewer.example:8080",
        "http://www.cellucid.com",
        "http://192.168.1.10:4173",
        "http://0.0.0.0:4173",
        # Neither of these is loopback; only an exact match may be exempt.
        "http://localhost.viewer.example",
        "http://127.0.0.1.viewer.example",
        # Integer-encoded 127.0.0.1: not a recognized literal, so not exempt.
        "http://2130706433",
    ],
)
def test_plaintext_http_web_source_is_refused_for_non_loopback_hosts(
    source_url: str,
    tmp_path: Path,
) -> None:
    """The unpinned inventory carries the hashes, so http off-machine is rewritable.

    Every asset is SHA-256 verified against ``cellucid-web-assets.json``, but
    that inventory is fetched from the same origin with nothing pinning it. Over
    plaintext HTTP an on-path attacker serves its own assets *and* its own
    hashes, verification passes, and the result is executed as the viewer UI.
    """
    from cellucid.web_cache import ensure_web_ui_cached

    with pytest.raises(ValueError, match="must use https"):
        ensure_web_ui_cached(
            cache_dir=tmp_path / "cache",
            source_url=source_url,
            show_progress=False,
        )


@pytest.mark.parametrize(
    "source_url",
    [
        "http://127.0.0.1:4173",
        "http://127.0.0.1",
        "http://127.1.2.3:9000",
        "http://localhost:4173",
        "http://LOCALHOST:4173",
        "http://[::1]:4173",
        "https://viewer.example",
        "https://www.cellucid.com",
    ],
)
def test_loopback_http_and_any_https_web_source_stay_accepted(source_url: str) -> None:
    """Serving a locally built web app over loopback is a documented path.

    ``docs/user_guide/web_app/b_data_loading/04_server_tutorial.md`` pins
    ``--web-source-url http://127.0.0.1:4173`` for a build from the checked-out
    repository. Loopback traffic never leaves the machine, so there is no
    on-path position for an attacker to occupy.
    """
    from cellucid.web_cache import _require_source_url

    assert _require_source_url(source_url) == source_url


def test_a_cache_recorded_against_a_plaintext_http_source_is_refused(
    monkeypatch,
    tmp_path: Path,
) -> None:
    """The scheme rule also guards the cached source-control file on read."""
    import json as _json

    from cellucid import web_cache

    _install_fetch_fixture(monkeypatch, build_id="build-1", assets=_asset_payloads("build-1"))
    cache_dir = tmp_path / "cache"
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir,
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )

    (cache_dir / ".cellucid-web-source.json").write_text(
        _json.dumps({"version": 1, "source_url": "http://viewer.example"}, separators=(",", ":")),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="must use https"):
        web_cache.verify_web_ui_cache(cache_dir)


def test_cache_establishment_is_the_exact_current_default() -> None:
    import inspect

    from cellucid.jupyter import AnnDataViewer
    from cellucid.web_cache import ensure_web_ui_cached

    assert inspect.signature(ensure_web_ui_cached).parameters["force"].default is True
    assert (
        inspect.signature(AnnDataViewer.ensure_web_ui_cached)
        .parameters["force"]
        .default
        is True
    )


def test_server_start_propagates_cache_initialization_failure(
    monkeypatch,
    tmp_path: Path,
) -> None:
    def fail(**kwargs):
        assert kwargs["force"] is True
        raise OSError("cache directory is read-only")

    monkeypatch.setattr("cellucid.web_cache.ensure_web_ui_cached", fail)
    server = _anndata_server(
        quiet=True,
        serve_web_ui=True,
        web_source_url="https://viewer.example",
        web_cache_dir=tmp_path / "web-cache",
    )

    with pytest.raises(OSError, match="read-only"):
        server.start_background()
    assert server._server is None
    assert server.is_running() is False


def test_the_server_reports_exact_viewer_generation_establishment(
    monkeypatch,
    tmp_path: Path,
) -> None:
    detail_calls: list[tuple[str, str]] = []
    success_calls: list[str] = []
    cache_calls: list[dict[str, object]] = []

    monkeypatch.setattr(
        "cellucid.anndata_server.print_detail",
        lambda label, value: detail_calls.append((label, value)),
    )
    monkeypatch.setattr(
        "cellucid.anndata_server.print_success",
        lambda message: success_calls.append(message),
    )
    monkeypatch.setattr(
        "cellucid.web_cache.ensure_web_ui_cached",
        lambda **kwargs: cache_calls.append(kwargs) or _established(kwargs),
    )
    server = _anndata_server(
        host="127.0.0.1",
        quiet=False,
        serve_web_ui=True,
        web_source_url="https://viewer.example",
        web_cache_dir=tmp_path / "web-cache",
    )

    server.start_background()
    try:
        assert (
            "Viewer UI generation",
            "establishing exact configured source",
        ) in detail_calls
        assert "Viewer UI generation established" in success_calls
        assert len(cache_calls) == 1
        assert cache_calls[0]["force"] is True
        assert cache_calls[0]["source_url"] == "https://viewer.example"
    finally:
        server.stop()


def test_the_server_reserves_inventory_and_unlisted_asset_paths(
    monkeypatch,
    tmp_path: Path,
) -> None:
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    _install_fetch_fixture(
        monkeypatch,
        build_id="build-1",
        assets=assets,
    )
    cache_dir = tmp_path / "cache"
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir,
        source_url="https://viewer.example",
        force=True,
        show_progress=False,
    )

    server = _anndata_server(
        host="127.0.0.1",
        quiet=True,
        serve_web_ui=True,
        web_source_url="https://viewer.example",
        web_cache_dir=cache_dir,
    )
    server.start_background()
    assert server._server is not None
    host, port = server._server.server_address
    try:
        connection = http.client.HTTPConnection(host, port, timeout=5)
        try:
            connection.request(
                "GET",
                "/?viewer=true&viewerId=viewer-1&viewerToken=secret-1",
            )
            response = connection.getresponse()
            assert response.status == 200
            assert response.read() == assets["index.html"][0]
        finally:
            connection.close()

        for path in ("/assets/not-listed.js", "/cellucid-web-assets.json"):
            connection = http.client.HTTPConnection(host, port, timeout=5)
            try:
                connection.request("GET", path)
                response = connection.getresponse()
                assert response.status == 404
                response.read()
            finally:
                connection.close()
    finally:
        server.stop()


def _conformance_build() -> tuple[dict[str, tuple[bytes, str]], tuple[str, ...]]:
    """The web build the isolation conformance describes: its files, and the
    pages its inventory lists as served without the isolation headers."""
    build = ISOLATION_CONFORMANCE["build"]
    index = _asset_payloads("build-1")["index.html"][0]
    assets = {
        path: (index if path == "index.html" else f"{path}\n".encode(), content_type)
        for path, content_type in build["files"].items()
    }
    return assets, tuple(build["pagesWithoutIsolationHeaders"])


def _serving_the_conformance_build(monkeypatch, tmp_path: Path):
    """A server of one small dataset beside the conformance's web build (not started)."""
    assets, unisolated = _conformance_build()
    _install_fetch_fixture(
        monkeypatch, build_id="build-1", assets=assets, pages_without_isolation_headers=unisolated
    )
    return _anndata_server(
        host="127.0.0.1",
        quiet=True,
        serve_web_ui=True,
        web_source_url="https://viewer.example",
        web_cache_dir=tmp_path / "cache",
    )


def _answer(server, method: str, path: str, headers: dict[str, str] | None = None):
    """One request to a started server: its status and its headers, as sent."""
    host, port = server._server.server_address
    connection = http.client.HTTPConnection(host, port, timeout=10)
    try:
        connection.request(method, path, headers=headers or {})
        response = connection.getresponse()
        response.read()
        return response.status, response.getheaders()
    finally:
        connection.close()


def _isolation_headers_sent(headers: list[tuple[str, str]]) -> dict[str, list[str]]:
    """Every value each isolation header was sent with, by its name; a header not sent is absent."""
    sent: dict[str, list[str]] = {}
    for name in ISOLATION_CONFORMANCE["isolationHeaders"]:
        values = [value for key, value in headers if key.lower() == name.lower()]
        if values:
            sent[name] = values
    return sent


@pytest.mark.core
def test_cellucid_r_holds_the_same_isolation_headers_conformance() -> None:
    assert_shared_file(
        "tests/fixtures/isolation_headers_conformance.json",
        "tests/testthat/fixtures/isolation_headers_conformance.json",
        repository="cellucid-r",
    )


@pytest.mark.core
def test_the_isolation_headers_are_the_ones_the_server_sends() -> None:
    from cellucid._server_base import ISOLATION_HEADERS

    assert dict(ISOLATION_HEADERS) == ISOLATION_CONFORMANCE["isolationHeaders"]


@pytest.mark.core
def test_every_answer_of_the_web_app_carries_the_isolation_headers_and_no_other_does(
    monkeypatch,
    tmp_path: Path,
) -> None:
    """The shared table, case by case: every kind of answer to a path of the
    web app (the page, a script, any other file, a ``HEAD``, an error) carries
    the three headers, the page the inventory lists none, and the server's own
    routes none, read by whichever origin CORS allows."""
    expected_headers = {name: [value] for name, value in ISOLATION_CONFORMANCE["isolationHeaders"].items()}
    servers = {
        True: _serving_the_conformance_build(monkeypatch, tmp_path),
        False: _anndata_server(host="127.0.0.1", quiet=True, serve_web_ui=False),
    }
    differences: list[str] = []
    try:
        for server in servers.values():
            server.start_background()
        for case in ISOLATION_CONFORMANCE["cases"]:
            server = servers[case["serveWebUi"]]
            store = "/" + server._datasets_document()["datasets"][0]["anndata"]["file"]["url"]
            status, headers = _answer(
                server, case["method"], case["path"].replace("{store}", store), case["requestHeaders"]
            )
            answered = {
                "status": status,
                "isolation": _isolation_headers_sent(headers),
                "allowOrigin": dict(headers).get("Access-Control-Allow-Origin"),
            }
            expected = {
                "status": case["status"],
                "isolation": expected_headers if case["isolated"] else {},
                "allowOrigin": case["allowOrigin"],
            }
            if answered != expected:
                served = "beside the web app" if case["serveWebUi"] else "without the web app"
                differences.append(
                    f"{case['about']} ({case['method']} {case['path']}, {served}): {answered}, expected {expected}"
                )
    finally:
        for server in servers.values():
            server.stop()
    assert not differences, "\n".join(differences)


def test_the_channel_upgrade_and_a_widgets_answers_carry_no_isolation_headers(
    monkeypatch,
    tmp_path: Path,
) -> None:
    """No embedder policy checks a WebSocket, and a widget's page reads the
    dataset through the kernel: neither answer is the web app's."""
    server = _serving_the_conformance_build(monkeypatch, tmp_path)
    server.start_background()
    try:
        host, port = server._server.server_address
        with socket.create_connection((host, port), timeout=10) as client:
            client.sendall(
                (
                    "GET /_cellucid/ws HTTP/1.1\r\n"
                    f"Host: {host}:{port}\r\n"
                    "Upgrade: websocket\r\nConnection: Upgrade\r\n"
                    "Sec-WebSocket-Key: dGhlIHNhbXBsZSBub25jZQ==\r\nSec-WebSocket-Version: 13\r\n"
                    f"Origin: http://{host}:{port}\r\n\r\n"
                ).encode("ascii")
            )
            head = b""
            while b"\r\n\r\n" not in head:
                received = client.recv(4096)
                assert received, "the server closed the connection before answering the upgrade"
                head += received
        upgrade = head.split(b"\r\n\r\n", 1)[0].decode("ascii").lower()
        assert upgrade.startswith("http/1.1 101 ")
        assert "cross-origin-" not in upgrade

        for path in ("_cellucid/health", "_cellucid/datasets", "nothing"):
            _status, headers, _body = server.answer_request("GET", path, None)
            assert not {name.lower() for name in headers} & {
                name.lower() for name in ISOLATION_CONFORMANCE["isolationHeaders"]
            }
    finally:
        server.stop()


def test_a_running_server_answers_by_the_build_its_cache_holds_now(
    monkeypatch,
    tmp_path: Path,
) -> None:
    """The list of pages served without the headers is the cached build's: a
    build replaced under a running server is served by its own list, and a
    cache that can no longer be read still answers, with an error."""
    from cellucid import web_cache

    assets, unisolated = _conformance_build()
    server = _serving_the_conformance_build(monkeypatch, tmp_path)
    server.start_background()
    isolated = {name: [value] for name, value in ISOLATION_CONFORMANCE["isolationHeaders"].items()}
    try:
        listed = "/" + unisolated[0]
        other = "/assets/auth/callback.html"
        assert _isolation_headers_sent(_answer(server, "GET", listed)[1]) == {}
        for path in (other, "/"):
            assert _isolation_headers_sent(_answer(server, "GET", path)[1]) == isolated, path

        # The source publishes another build, whose inventory lists the other
        # page and the app's own: a listed page is left out at every address
        # that serves it, the root among them.
        _install_fetch_fixture(
            monkeypatch, build_id="build-1", assets=assets, pages_without_isolation_headers=(other[1:], "index.html")
        )
        web_cache.ensure_web_ui_cached(
            cache_dir=tmp_path / "cache", source_url="https://viewer.example", force=True, show_progress=False
        )
        assert _isolation_headers_sent(_answer(server, "GET", listed)[1]) == isolated
        for path in (other, "/", "/index.html", "/?viewer=true"):
            assert _isolation_headers_sent(_answer(server, "HEAD", path)[1]) == {}, path

        (tmp_path / "cache" / "cellucid-web-assets.json").unlink()
        status, headers = _answer(server, "GET", "/")
        assert status == 500
        assert _isolation_headers_sent(headers) == isolated
    finally:
        server.stop()


def test_cache_cleanup_failure_is_propagated(monkeypatch, tmp_path: Path) -> None:
    from cellucid.web_cache import clear_web_cache

    cache_dir = tmp_path / "cache"
    cache_dir.mkdir()
    (cache_dir / "index.html").write_text("old", encoding="utf-8")

    monkeypatch.setattr(
        "cellucid.web_cache._remove_web_cache_dir",
        mock.Mock(side_effect=OSError("cannot remove cache")),
    )
    with pytest.raises(OSError, match="cannot remove cache"):
        clear_web_cache(cache_dir=cache_dir)


def test_an_asset_is_verified_once_per_version_not_on_every_request(monkeypatch, tmp_path: Path) -> None:
    """Hashing every asset on every request would put seconds before a first
    frame (measured: 26_decisions_served_store_and_widgets.md)."""
    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    _install_fetch_fixture(monkeypatch, build_id="build-1", assets=assets)
    cache_dir = tmp_path / "cache"
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False
    )
    hashed: list[str] = []
    loaded: list[Path] = []
    verify, load = web_cache._verify_asset_bytes, web_cache._load_cached_inventory
    monkeypatch.setattr(web_cache, "_verify_asset_bytes", lambda asset, data: (hashed.append(asset.path), verify(asset, data)))
    monkeypatch.setattr(web_cache, "_load_cached_inventory", lambda path, **kw: (loaded.append(path), load(path, **kw))[1])
    for _ in range(5):
        assert web_cache.read_cached_web_asset(cache_dir, "assets/js/app.js")[0] == assets["assets/js/app.js"][0]
    assert hashed == ["assets/js/app.js"]
    assert len(loaded) == 1
    # A replaced file is a new version: checked again, and refused when wrong.
    target = cache_dir / "assets" / "js" / "app.js"
    target.unlink()
    target.write_bytes(b"x" * len(assets["assets/js/app.js"][0]))
    with pytest.raises(ValueError, match="sha256"):
        web_cache.read_cached_web_asset(cache_dir, "assets/js/app.js")


def test_an_asset_rewritten_in_place_with_its_time_put_back_is_checked_again(
    monkeypatch, tmp_path: Path
) -> None:
    """Size, modification time and inode survive a rewrite in place whose time
    is restored; the status-change time does not, so the asset is checked again."""
    import os

    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    _install_fetch_fixture(monkeypatch, build_id="build-1", assets=assets)
    cache_dir = tmp_path / "cache"
    web_cache.ensure_web_ui_cached(
        cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False
    )
    good = assets["assets/js/app.js"][0]
    assert web_cache.read_cached_web_asset(cache_dir, "assets/js/app.js")[0] == good
    target = cache_dir / "assets" / "js" / "app.js"
    before = target.stat()
    with target.open("r+b") as file:
        file.write(b"x" * len(good))
    os.utime(target, ns=(before.st_atime_ns, before.st_mtime_ns))
    after = target.stat()
    assert (after.st_size, after.st_mtime_ns, after.st_ino) == (before.st_size, before.st_mtime_ns, before.st_ino)
    with pytest.raises(ValueError, match="sha256"):
        web_cache.read_cached_web_asset(cache_dir, "assets/js/app.js")


def test_a_cache_of_the_published_build_is_used_without_downloading_it_again(monkeypatch, tmp_path: Path) -> None:
    """Every server start reads the source's inventory; when the cache holds that
    very build, verified file by file, nothing else is downloaded."""
    from cellucid import web_cache

    cache_dir = tmp_path / "cache"
    calls = _install_fetch_fixture(monkeypatch, build_id="build-1", assets=_asset_payloads("build-1"))
    web_cache.ensure_web_ui_cached(cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False)
    before = _cache_snapshot(cache_dir)
    calls.clear()
    summary = web_cache.ensure_web_ui_cached(cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False)
    assert calls == ["cellucid-web-assets.json"]
    assert (summary.downloaded_files, summary.downloaded_bytes, summary.skipped_files) == (0, 0, 3)
    assert _cache_snapshot(cache_dir) == before

    # A cached file that no longer verifies is not trusted: the build is staged
    # again, the damaged file downloaded and the intact ones copied.
    (cache_dir / "assets/css/main.css").write_bytes(b"damaged")
    calls.clear()
    summary = web_cache.ensure_web_ui_cached(cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False)
    assert calls == ["cellucid-web-assets.json", "assets/css/main.css"]
    assert (summary.downloaded_files, summary.skipped_files) == (1, 2)
    assert _cache_snapshot(cache_dir) == before


def test_a_new_build_downloads_only_the_files_it_changed(monkeypatch, tmp_path: Path) -> None:
    from cellucid import web_cache

    cache_dir = tmp_path / "cache"
    _install_fetch_fixture(monkeypatch, build_id="build-1", assets=_asset_payloads("build-1"))
    web_cache.ensure_web_ui_cached(cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False)
    new_assets = _asset_payloads("build-2")
    calls = _install_fetch_fixture(monkeypatch, build_id="build-2", assets=new_assets)
    summary = web_cache.ensure_web_ui_cached(cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False)
    assert calls[0] == "cellucid-web-assets.json"
    assert sorted(calls[1:]) == ["assets/js/app.js", "index.html"]
    changed = sum(len(new_assets[path][0]) for path in ("assets/js/app.js", "index.html"))
    assert (summary.build_id, summary.downloaded_files, summary.downloaded_bytes, summary.skipped_files) == ("build-2", 2, changed, 1)
    assert web_cache.verify_web_ui_cache(cache_dir, expected_source_url="https://viewer.example").build_id == "build-2"
    for path, (payload, _content_type) in new_assets.items():
        assert (cache_dir / path).read_bytes() == payload


def test_a_build_is_downloaded_several_files_at_once(monkeypatch, tmp_path: Path) -> None:
    """Fetched one after the other, a build of over a thousand files takes
    minutes (measured: 26_decisions_served_store_and_widgets.md). Here every
    download waits until another is in flight with it, which one at a time
    never is."""
    import threading

    from cellucid import web_cache

    assets = _asset_payloads("build-1")
    _install_fetch_fixture(monkeypatch, build_id="build-1", assets=assets)
    fetch = web_cache._fetch_web_response
    together = threading.Barrier(2, timeout=10)
    in_flight = {"now": 0, "most": 0}
    lock = threading.Lock()

    def overlapping(*, source_url: str, asset_path: str, timeout: float):
        if asset_path == web_cache.WEB_ASSET_INVENTORY_FILENAME:
            return fetch(source_url=source_url, asset_path=asset_path, timeout=timeout)
        with lock:
            in_flight["now"] += 1
            in_flight["most"] = max(in_flight["most"], in_flight["now"])
        if asset_path != "index.html":
            together.wait()
        with lock:
            in_flight["now"] -= 1
        return fetch(source_url=source_url, asset_path=asset_path, timeout=timeout)

    monkeypatch.setattr(web_cache, "_fetch_web_response", overlapping)
    web_cache.ensure_web_ui_cached(cache_dir=tmp_path / "cache", source_url="https://viewer.example", force=True, show_progress=False)
    assert in_flight["most"] >= 2


def test_offline_a_verified_cache_is_served_and_anything_else_says_what_is_missing(monkeypatch, tmp_path: Path) -> None:
    """Offline start parity with the R package: the source cannot be
    read; a cache whose every file matches its inventory is served, an
    unverified one or none is refused with the shared words."""
    from cellucid import web_cache

    cache_dir = tmp_path / "cache"
    _install_fetch_fixture(monkeypatch, build_id="build-1", assets=_asset_payloads("build-1"))
    web_cache.ensure_web_ui_cached(cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False)

    def offline(*, source_url: str, asset_path: str, timeout: float):
        raise OSError("Network is unreachable")

    monkeypatch.setattr(web_cache, "_fetch_web_response", offline)
    summary = web_cache.ensure_web_ui_cached(cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False)
    assert (summary.build_id, summary.unreachable, summary.downloaded_files) == ("build-1", "Network is unreachable", 0)
    assert web_cache.WEB_APP_OFFLINE_NOTICE.format(source=summary.source_url, build_id=summary.build_id) == (
        "Could not reach https://viewer.example; serving the cached web app (build build-1)."
    )

    (cache_dir / "assets/js/app.js").write_bytes(b"changed")
    with pytest.raises(RuntimeError) as unverified:
        web_cache.ensure_web_ui_cached(cache_dir=cache_dir, source_url="https://viewer.example", force=True, show_progress=False)
    assert str(unverified.value).startswith(
        "The Cellucid web app could not be downloaded from https://viewer.example (Network is unreachable), "
        f"and the copy cached in {cache_dir} does not check out ("
    )
    assert "assets/js/app.js" in str(unverified.value)
    assert str(unverified.value).endswith(
        "Connect to the internet once, or set web_cache_dir to a folder that holds a verified build."
    )

    with pytest.raises(RuntimeError) as missing:
        web_cache.ensure_web_ui_cached(cache_dir=tmp_path / "none", source_url="https://viewer.example", force=True, show_progress=False)
    assert str(missing.value) == (
        "The Cellucid web app could not be downloaded from https://viewer.example (Network is unreachable), "
        f"and no copy of it is cached in {tmp_path / 'none'}. "
        "Connect to the internet once, or set web_cache_dir to a folder that holds a verified build."
    )


def test_a_server_started_offline_says_it_serves_the_cached_build_even_when_quiet(monkeypatch, tmp_path: Path) -> None:
    printed: list[str] = []
    monkeypatch.setattr("cellucid.anndata_server.console_print", lambda *values, **_: printed.append(" ".join(map(str, values))))
    monkeypatch.setattr(
        "cellucid.web_cache.ensure_web_ui_cached",
        lambda **kwargs: _established(kwargs, unreachable="Network is unreachable"),
    )
    server = _anndata_server(quiet=True, serve_web_ui=True, web_source_url="https://viewer.example", web_cache_dir=tmp_path / "web-cache")
    server.start_background()
    try:
        assert any(
            "Could not reach https://viewer.example; serving the cached web app (build build-1)." in line for line in printed
        )
    finally:
        server.stop()
