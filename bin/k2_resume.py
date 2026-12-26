#!/usr/bin/env python3
"""Run Kraken2's k2 with NCBI downloads that RESUME after a dropped connection.

    python bin/k2_resume.py <k2 arguments...>      e.g.  k2_resume.py download-library --db DB --library bacteria

k2 itself is read unchanged from the env-classify environment (K2 environment variable overrides the path). Its
http_download_file2 / http_download_file are replaced, for ftp.ncbi.nlm.nih.gov only, by a download that
  - resumes a dropped transfer from the last byte: HTTPS Range requests (default) or FTP REST (K2_PROTOCOL=ftp);
    a drop after progress reconnects at once; only MAX_TRIES (60) drops in a row with no progress give up,
    and then the caller's restart loop takes over (the .part file is kept, so that resumes too),
  - writes to <file>.part and renames it only once its size matches the server's and its MD5 matches NCBI's
    md5checksums.txt (or <file>.md5 / MD5SUM.txt), so a truncated or altered file is never used,
  - has a 300 s timeout on each connection, so a silently dropped connection becomes an error and is retried
    (not socket.setdefaulttimeout: that breaks the multiprocessing pipes of k2's worker processes).
Other servers (GTDB, SILVA, ...) keep k2's own code.

Why HTTPS is the default (tested 2026-12-20 from this server): FTP data from NCBI arrives altered on this network
(UniVec_Core, 921,849 bytes: ftplib and curl both received ~1.9-2.5 MB, differing from byte 167,968, and the
connection was cut after ~70 s every time), so FTP downloads fail their MD5 check forever. HTTPS is encrypted and
integrity-checked, and NCBI serves byte ranges, so it resumes just as FTP REST would.
"""
import ftplib
import http.client
import os
import sys
import time
import traceback
import urllib.parse

K2 = os.environ.get("K2", os.path.join(os.path.dirname(sys.executable), "k2"))
PROTOCOL = os.environ.get("K2_PROTOCOL", "https").lower()
MAX_TRIES = 60
TIMEOUT = 300

# k2's code is executed into THIS module's namespace (not imported as a separate module): worker processes
# (Python 3.15 starts them with forkserver, which re-imports the main module by path) then get k2 + the
# replacement together. k2's own "if __name__ == '__main__'" block is kept from running during the load.
_name = __name__
__name__ = "k2_resume_loading"
with open(K2) as _fh:
    exec(compile(_fh.read(), K2, "exec"), globals())
__name__ = _name

NCBI = NCBI_SERVER                 # "ftp.ncbi.nlm.nih.gov" (serves both FTP and HTTPS)
_orig_file2 = http_download_file2
_orig_file = http_download_file


class Missing(Exception):
    """The file does not exist on the server (HTTP 404 / FTP 550)."""


class _Https:
    def __init__(self):
        self.c = None

    def _conn(self):
        if self.c is None:
            self.c = http.client.HTTPSConnection(NCBI, timeout=TIMEOUT)
        return self.c

    def drop(self):
        if self.c is not None:
            try:
                self.c.close()
            except Exception:
                pass
        self.c = None

    def text(self, path):                    # small file as text, or None if missing
        c = self._conn()
        c.request("GET", path)
        r = c.getresponse()
        body = r.read()
        if r.status == 404:
            return None
        if r.status != 200:
            raise IOError("HTTP {} {} for {}".format(r.status, r.reason, path))
        return body.decode(errors="replace")

    def size(self, path):
        c = self._conn()
        c.request("HEAD", path)
        r = c.getresponse()
        r.read()
        if r.status == 404:
            raise Missing(path)
        if r.status != 200:
            raise IOError("HTTP {} {} for {}".format(r.status, r.reason, path))
        return int(r.getheader("Content-Length"))

    def fetch(self, path, out, offset):     # append bytes [offset, end) to the open file out
        c = self._conn()
        c.request("GET", path, headers={"Range": "bytes={}-".format(offset)} if offset else {})
        r = c.getresponse()
        if r.status == 404:
            r.read()
            raise Missing(path)
        if offset and r.status == 200:      # server ignored the range: start the file again
            out.seek(0)
            out.truncate()
        elif r.status not in (200, 206):
            r.read()
            raise IOError("HTTP {} {} for {}".format(r.status, r.reason, path))
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            out.write(b)


class _Ftp:
    def __init__(self):
        self.f = None

    def _conn(self):
        if self.f is None:
            self.f = ftplib.FTP(NCBI, timeout=TIMEOUT)
            self.f.login()
            self.f.sendcmd("TYPE I")
        return self.f

    def drop(self):
        if self.f is not None:
            try:
                self.f.close()
            except Exception:
                pass
        self.f = None

    def text(self, path):
        lines = []
        try:
            self._conn().retrlines("RETR " + path, lines.append)
        except ftplib.error_perm:
            return None
        return "\n".join(lines)

    def size(self, path):
        try:
            self._conn().sendcmd("TYPE I")  # retrlines leaves the session in ASCII mode
            return self._conn().size(path)
        except ftplib.error_perm:
            raise Missing(path)

    def fetch(self, path, out, offset):
        self._conn().retrbinary("RETR " + path, out.write, blocksize=1 << 20, rest=offset or None)


RETRY_ERRORS = (http.client.HTTPException, IOError, EOFError) + ftplib.all_errors


def _remote_path(url):
    url = url.strip()
    if "://" in url:
        url = urllib.parse.urlsplit(url).path
    return "/" + url.lstrip("/")


def _load_md5(conn, rdir, filename, md5):
    for name in ("md5checksums.txt", filename + ".md5", "MD5SUM.txt"):
        body = conn.text(rdir + "/" + name)
        if body is None:
            continue
        for line in body.splitlines():
            parts = line.split()
            if len(parts) >= 2:
                md5[os.path.basename(parts[1])] = parts[0]
        return


def resume_download(server, urls, save_to=None, md5sums=None):
    if not (isinstance(server, str) and server == NCBI):
        return _orig_file2(server, urls, save_to, md5sums)
    md5 = md5sums if md5sums else {}
    conn = _Ftp() if PROTOCOL == "ftp" else _Https()
    scheme = "ftp" if PROTOCOL == "ftp" else "https"
    try:
        for url in urls:
            rpath = _remote_path(url)
            rdir, filename = os.path.dirname(rpath), os.path.basename(rpath)
            local = os.path.join(save_to, filename) if save_to else os.path.abspath(url.strip().lstrip("/"))
            os.makedirs(os.path.dirname(local), exist_ok=True)
            part = local + ".part"
            tries = 0
            last = os.path.getsize(part) if os.path.exists(part) else 0
            while True:
                try:
                    if filename not in md5:
                        _load_md5(conn, rdir, filename, md5)
                    want = md5.get(filename)
                    if os.path.exists(local) and want and hash_file(local) == want:
                        LOG.info("Already downloaded {:s}\n".format(local))
                        break
                    size = conn.size(rpath)
                    have = os.path.getsize(part) if os.path.exists(part) else 0
                    if have > size:
                        os.remove(part)
                        have = 0
                    if have < size:
                        if have:
                            LOG.info("Resuming {:s}://{:s}{:s} at {:d} of {:d} bytes\n".format(scheme, NCBI, rpath, have, size))
                        else:
                            LOG.info("Beginning download of {:s}://{:s}{:s}\n".format(scheme, NCBI, rpath))
                        with open(part, "ab") as f:
                            conn.fetch(rpath, f, have)
                    got = os.path.getsize(part)
                    if got != size:
                        raise IOError("incomplete: {} of {} bytes".format(got, size))
                    if want and hash_file(part) != want:
                        os.remove(part)
                        last = 0
                        raise IOError("MD5 mismatch, downloading again")
                    os.replace(part, local)
                    LOG.info("Saved {:s} ({:s})\n".format(local, "md5 ok" if want else "size ok, no md5 on server"))
                    break
                except Missing as e:
                    LOG.warning("Cannot find file: {}.\n".format(e))
                    break
                except RETRY_ERRORS as e:
                    conn.drop()
                    now = os.path.getsize(part) if os.path.exists(part) else 0
                    if now > last:      # the connection dropped but bytes arrived: resume at once, no try used
                        last, tries, wait = now, 0, 2
                    else:               # no progress: back off, and give up after MAX_TRIES in a row
                        tries += 1
                        if tries >= MAX_TRIES:
                            raise RuntimeError("download of {} made no progress in {} tries: {!r}".format(rpath, tries, e))
                        wait = min(60, 5 * tries)
                    LOG.warning("{:s} {:s}: {!r}; {:d} bytes so far; retry in {:d} s (no-progress tries {:d}/{:d})\n".format(
                        scheme, rpath, e, now, wait, tries, MAX_TRIES))
                    time.sleep(wait)
    finally:
        conn.drop()


def resume_download_url(url, local_name=None, call_back=None):
    if urllib.parse.urlsplit(url).netloc != NCBI:
        return _orig_file(url, local_name, call_back)
    name = os.path.basename(urllib.parse.urlsplit(url).path)
    save_to = os.path.dirname(os.path.abspath(local_name)) if local_name else os.getcwd()
    resume_download(NCBI, [url], save_to=save_to)
    if local_name and os.path.basename(local_name) != name:
        os.replace(os.path.join(save_to, name), os.path.abspath(local_name))


http_download_file2 = resume_download
http_download_file = resume_download_url

if __name__ == "__main__":
    sys.argv = [K2] + sys.argv[1:]
    try:
        k2_main()
    except KeyboardInterrupt:
        pass
    except Exception:
        LOG.stop_thread()
        LOG.error(traceback.format_exc())
        sys.exit(1)
