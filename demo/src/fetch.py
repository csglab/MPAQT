"""Resumable staging on a network-enabled node, with input provenance."""
import contextlib
import dataclasses
import errno
import ftplib
import hashlib
import http.client
import json
import os
import posixpath
import re
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request

from manifest import relative_asset

MIB = 1024 * 1024
HTTP_CHUNK = 32 * MIB
EBI_GLOBUS = "https://g-a8b222.dd271.03c0.data.globus.org"
TRANSFER_ERRORS = (OSError, EOFError, ftplib.Error, http.client.HTTPException)


def request(url, headers=None):
    return urllib.request.urlopen(urllib.request.Request(
        url, headers={"User-Agent": "MPAQT-public-demo/2.5.1", **(headers or {})}), timeout=120)


def write_json(path, data):
    with tempfile.NamedTemporaryFile("w",dir=path.parent,prefix=path.name+".",suffix=".tmp",
                                     encoding="utf-8",delete=False) as f:
        json.dump(data,f,sort_keys=True,indent=2)
        f.write("\n")
    os.replace(f.name,path)


def file_digest(path, algorithm="sha256", multipart=0):
    h = hashlib.new(algorithm)
    parts = 0
    with path.open("rb") as source:
        while True:
            block = source.read((multipart or 4) * MIB)
            if not block:
                break
            if multipart:
                h.update(hashlib.md5(block).digest())
                parts += 1
            else:
                h.update(block)
    return f"{h.hexdigest()}-{parts}" if multipart else h.hexdigest()


def fingerprint(path):
    info = path.stat()
    return [info.st_size, info.st_mtime_ns]


def receipt_path(path):
    return path.with_name(path.name + ".json")


def check_receipt(path, expected):
    record = receipt_path(path)
    if record.is_file() and path.is_file():
        data = json.loads(record.read_text())
        if isinstance(expected, dict) and (data.get("local_digest") != expected["digest"]
                or (expected["size"] and path.stat().st_size != expected["size"])):
            return None
        if data.get("source") == expected and data.get("file") == fingerprint(path):
            return data
    return None


def http_transfer(asset, tmp, offset, ebi, allow_replay=False, url=None):
    # ENA files can be several GB. Small explicit ranges also work through
    # proxies that cap each response. Never reopen an existing prefix with "wb".
    end = min(offset + HTTP_CHUNK, asset.size) - 1 if ebi and asset.size else None
    headers = {"Accept-Encoding": "identity"}
    if offset or end is not None:
        headers["Range"] = f"bytes={offset}-" + (str(end) if end is not None else "")
    if asset.part_mib:
        headers["If-Match"] = '"' + asset.digest + '"'
    with request(url or asset.url, headers) as resp:
        content_type = resp.headers.get("Content-Type", "").split(";", 1)[0].strip().lower()
        if content_type in ("text/html", "application/xhtml+xml"):
            raise OSError("Download route returned an HTML page")
        if resp.status == 206:
            match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", resp.headers.get("Content-Range", ""))
            if not match:
                raise OSError("Invalid HTTP Content-Range")
            start, last, total = map(int, match.groups())
            if start != offset or not start <= last < total or (end is not None and last > end):
                raise OSError("Server returned the wrong byte range")
            expected = last - start + 1
        elif resp.status == 200 and (not offset or not ebi or allow_replay):
            expected = int(resp.headers.get("Content-Length", 0))
            if asset.size and expected and expected != asset.size:
                raise OSError(f"Full HTTP response advertises {expected} bytes; expected {asset.size}")
            total = asset.size or expected
            if offset:
                # Some mirrors can only return the entire file. Check their stream
                # against the saved prefix before appending, preserving the partial.
                remaining = offset
                with tmp.open("rb") as prefix:
                    while remaining:
                        block = resp.read(min(MIB,remaining))
                        if not block or prefix.read(len(block)) != block:
                            raise OSError("Server could not replay the saved prefix")
                        remaining -= len(block)
                expected = max(0,expected-offset)
                if total and offset==total: return True
        elif resp.status == 200:
            raise OSError("Server ignored the HTTP resume offset")
        else:
            raise OSError("Unexpected HTTP status " + str(resp.status))
        if asset.size and total and asset.size != total:
            raise OSError("Remote file size differs from the manifest: " + asset.name)
        if asset.part_mib and resp.headers.get("ETag", "").strip('"') != asset.digest:
            raise ValueError("Public S3 object changed: " + asset.name)
        if expected and total and expected > total-offset:
            raise OSError("Response exceeds the requested file")
        count = 0
        with tmp.open("ab") as dest:
            while True:
                block = resp.read(MIB)
                if not block:
                    break
                count += len(block)
                if (expected and count > expected) or (total and offset + count > total):
                    raise OSError("Response exceeds the advertised range")
                dest.write(block)
        if not count or (expected and count != expected):
            raise OSError(f"Short HTTP response ({count} of {expected} bytes)")
        return not total or offset + count == total


def ftp_transfer(asset, tmp, offset, url):
    directory, filename = posixpath.split(urllib.parse.unquote(url.path))
    with ftplib.FTP(url.hostname, timeout=120) as ftp:
        ftp.login()
        ftp.cwd(directory)
        ftp.voidcmd("TYPE I")
        # All NeuroDiff FASTQs have published sizes and MD5s. Some ENA FTP
        # sessions reject SIZE even when the file can be retrieved.
        total = asset.size
        if not total:
            try:
                total = ftp.size(filename)
            except ftplib.error_perm as exc:
                if str(exc)[:3] not in ("500", "501", "502", "504", "550"):
                    raise
        if total and offset > total:
            raise OSError("FTP file is shorter than the saved prefix")
        if not total or offset < total:
            with tmp.open("ab") as dest:
                def append(block):
                    if total and dest.tell() + len(block) > total:
                        raise OSError("FTP response exceeds the remaining file size")
                    dest.write(block)
                ftp.retrbinary("RETR " + filename, append, blocksize=MIB, rest=offset or None)
        if total and tmp.stat().st_size != total:
            raise OSError("FTP connection ended before the complete file arrived")
        return True


def download_full(asset, tmp):
    url = urllib.parse.urlsplit(asset.url)
    ebi = url.hostname in ("ftp.ebi.ac.uk", "ftp.sra.ebi.ac.uk")
    routes = [("HTTPS", asset.url)]
    if ebi:
        routes.append(("FTP", url._replace(scheme="ftp").geturl()))
    if url.hostname == "ftp.sra.ebi.ac.uk" and url.path.startswith("/vol1/fastq/"):
        # ENA's EMBL-EBI Public Data collection exposes the same /vol1 files
        # on a separate HTTPS endpoint. The public FTP host also supports HTTP.
        routes.extend([("Globus HTTPS", EBI_GLOBUS + url.path),
                       ("HTTP", url._replace(scheme="http").geturl())])
    route = 0
    stalls = 0
    # Only consecutive attempts with zero new bytes consume the retry budget.
    while True:
        offset = tmp.stat().st_size if tmp.exists() else 0
        if asset.size and offset == asset.size:
            return
        if asset.size and offset > asset.size:
            raise ValueError(f"Oversized partial file: {tmp}")
        name, endpoint = routes[route]
        try:
            complete = (ftp_transfer(asset,tmp,offset,url) if name == "FTP"
                        else http_transfer(asset,tmp,offset,ebi,allow_replay=stalls>=max(2,len(routes)),url=endpoint))
            stalls = 0
            if complete:
                return
        except TRANSFER_ERRORS as exc:
            error_no = getattr(exc,"errno",None)
            if (error_no in (errno.ENOSPC, getattr(errno,"EDQUOT",122), errno.EROFS)
                    or (error_no in (errno.EACCES, errno.EPERM) and getattr(exc,"filename",None))):
                raise
            now = tmp.stat().st_size if tmp.exists() else 0
            if asset.size and now == asset.size:
                return  # A 426 can arrive after the last byte. fetch_asset verifies the MD5.
            stalls = 0 if now > offset else stalls + 1
            if stalls >= 10:
                raise OSError(f"{asset.name}: no progress after {stalls} attempts. "
                              f"Retained {now} bytes at {tmp}. Rerun the same command to resume. {exc}") from exc
            if not asset.size and now > 0 and now == offset and (
                isinstance(exc, urllib.error.HTTPError) and exc.code == 416 or
                isinstance(exc, ftplib.error_perm) and str(exc).startswith("550")
            ):
                # With no manifest size the full-file digest establishes EOF.
                if file_digest(tmp, "md5", asset.part_mib) == asset.digest:
                    return
            if now == offset:
                route = (route + 1) % len(routes)
            target = f" of {asset.size:,}" if asset.size else ""
            print(f"{name} interrupted for {asset.name} at {now:,}{target} bytes ({exc}). "
                  f"Resuming via {routes[route][0]}.", flush=True)
            time.sleep(min(30, 2 ** min(stalls,5)))


def fetch_asset(work, asset):
    dest = work / relative_asset(asset)
    dest.parent.mkdir(parents=True, exist_ok=True)
    spec = dataclasses.asdict(asset)
    receipt = check_receipt(dest, spec)
    if receipt:
        return receipt
    tmp = dest.with_name(dest.name + ".part")
    print(f"Staging {asset.name} (complete file)", flush=True)
    verified = dest.is_file() and (not asset.size or dest.stat().st_size == asset.size)
    if verified:
        verified = file_digest(dest, "md5", asset.part_mib) == asset.digest
    if not verified:
        if tmp.is_file() and asset.size and tmp.stat().st_size > asset.size:
            tmp.unlink()  # This prefix cannot belong to the complete published file.
        for attempt in range(2):
            download_full(asset, tmp)
            checksum = file_digest(tmp, "md5", asset.part_mib)
            if (not asset.size or tmp.stat().st_size == asset.size) and checksum == asset.digest:
                os.replace(tmp, dest)
                break
            tmp.unlink()
            if attempt:
                raise OSError(f"Repeated full-file checksum mismatch for {asset.name}: {checksum}")
            print(f"Restarting {asset.name} after a failed whole-file checksum", flush=True)
    record = {"source": spec, "file": fingerprint(dest), "local_digest": asset.digest,
              "algorithm": "s3-multipart-md5" if asset.part_mib else "md5"}
    write_json(receipt_path(dest), record)
    if urllib.parse.urlsplit(asset.url).hostname == "ftp.sra.ebi.ac.uk":
        print(f"Verified {asset.name}: {dest.stat().st_size:,} bytes, MD5 {asset.digest}", flush=True)
    return record
