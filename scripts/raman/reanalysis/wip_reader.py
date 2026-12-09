#!/usr/bin/env python3
"""Minimal, read-only reader for WITec Project (.wip) / Data (.wid) files.

Format knowledge follows the open-source wit_io toolbox (J. T. Holmi,
gitlab.com/jtholmi/wit_io; SoftwareX 18:101009, 2022) as documented in the
MIT-0 Python port `witio` 0.2.0 (PyPI). This module is an independent, minimal
re-implementation: it parses the WIT-tag tree lazily (large payloads are kept as
file offsets and only read on request), lists Data objects, and extracts
spectra (TDGraph), images (TDImage) and their spectral axes.

WIT-tag layout (little-endian): 8-byte magic ('WIT_PRCT', 'WIT_DATA',
'WIT_PR06', 'WIT_DA06'; 'WIT_PRCS' is accepted too), then recursively per tag:
uint32 NameLength, Name, uint32 Type, uint64 Start, uint64 End, payload.
Type: 0 tree, 2 double, 3 float, 4 int64, 5 int32, 6 datetime (7 x uint16),
7 uint8, 8 bool, 9 string array (uint32 length + bytes, repeated).

Files are treated as untrusted input: no code is evaluated, sizes are bounds
checked against the file length, and recursion depth is limited.
"""
import argparse
import json
import struct
import sys
from pathlib import Path

import numpy as np

MAGICS = (b'WIT_PRCT', b'WIT_DATA', b'WIT_PR06', b'WIT_DA06', b'WIT_PRCS')
LEAF_DTYPES = {2: '<f8', 3: '<f4', 4: '<i8', 5: '<i4', 6: '<u2', 7: 'u1'}
DATATYPE = {1: '<i8', 2: '<i4', 3: '<i2', 4: 'i1', 5: '<u4', 6: '<u2', 7: 'u1', 9: '<f4', 10: '<f8'}
EAGER_LIMIT = 1 << 16  # leaf payloads up to 64 KiB are read during parsing
MAX_DEPTH = 64


class Tag:
    __slots__ = ('name', 'type', 'start', 'end', 'children', '_value', '_fh')

    def __init__(self, name, ttype, start, end, fh):
        self.name, self.type, self.start, self.end = name, ttype, start, end
        self.children = []
        self._value = None
        self._fh = fh

    def find(self, name):
        for c in self.children:
            if c.name == name:
                return c
        return None

    def path(self, *names):
        node = self
        for n in names:
            node = node.find(n) if node is not None else None
        return node

    def raw(self):
        self._fh.seek(self.start)
        return self._fh.read(self.end - self.start)

    def value(self):
        if self._value is not None:
            return self._value
        raw = self.raw()
        if self.type == 9:
            out, off = [], 0
            while off + 4 <= len(raw):
                (n,) = struct.unpack_from('<I', raw, off)
                off += 4
                out.append(raw[off:off + n].decode('windows-1252', 'replace'))
                off += n
            val = out[0] if len(out) == 1 else out
        elif self.type == 8:
            val = np.frombuffer(raw, 'u1').astype(bool)
        elif self.type in LEAF_DTYPES:
            val = np.frombuffer(raw, LEAF_DTYPES[self.type])
        else:
            val = raw
        if len(raw) <= EAGER_LIMIT:
            self._value = val
        return val

    def scalar(self):
        v = self.value()
        if isinstance(v, np.ndarray):
            return v.item() if v.size == 1 else v
        return v


def parse(path):
    fh = open(path, 'rb')
    size = Path(path).stat().st_size
    magic = fh.read(8)
    if magic not in MAGICS:
        fh.close()
        raise ValueError('not a WIT-tag file: magic %r' % magic)

    def read_tag(depth):
        if depth > MAX_DEPTH:
            raise ValueError('tag tree too deep')
        head = fh.read(4)
        if len(head) < 4:
            return None
        (nlen,) = struct.unpack('<I', head)
        if nlen > 4096:
            raise ValueError('implausible tag name length %d at %d' % (nlen, fh.tell()))
        name = fh.read(nlen).decode('windows-1252', 'replace')
        ttype, start, end = struct.unpack('<IQQ', fh.read(20))
        if not (start <= end <= size):
            raise ValueError('tag %r payload out of bounds' % name)
        tag = Tag(name, ttype, start, end, fh)
        if ttype == 0:
            fh.seek(start)
            while fh.tell() < end:
                child = read_tag(depth + 1)
                if child is None:
                    break
                tag.children.append(child)
            fh.seek(end)
        else:
            if end - start <= EAGER_LIMIT:
                tag.value()
            fh.seek(end)
        return tag

    root = read_tag(0)
    return magic, root, fh


class Project:
    def __init__(self, path):
        self.path = str(path)
        self.magic, self.root, self._fh = parse(path)
        self.data = []
        droot = self.root.find('Data')
        if droot is not None:
            i = 0
            while True:
                cn, dt = droot.find('DataClassName %d' % i), droot.find('Data %d' % i)
                if cn is None or dt is None:
                    break
                self.data.append(DataObj(cn.scalar(), dt, self))
                i += 1
        self.by_id = {d.id: d for d in self.data if d.id is not None}

    def close(self):
        self._fh.close()


class DataObj:
    def __init__(self, cls, tag, project):
        self.cls, self.tag, self.project = cls, tag, project
        td = tag.find('TData')
        self.id = int(td.find('ID').scalar()) if td is not None and td.find('ID') is not None else None
        cap = td.find('Caption') if td is not None else None
        self.caption = cap.scalar() if cap is not None else None
        self.payload = tag.find(cls)

    def _int(self, name):
        t = self.payload.find(name) if self.payload is not None else None
        return int(t.scalar()) if t is not None else None

    def summary(self):
        d = {'id': self.id, 'class': self.cls, 'caption': self.caption}
        if self.cls in ('TDGraph', 'TDImage', 'TDBitmap') and self.payload is not None:
            for k in ('SizeX', 'SizeY', 'SizeGraph'):
                v = self._int(k)
                if v is not None:
                    d[k] = v
            for k in ('XTransformationID', 'XInterpretationID', 'SpaceTransformationID',
                      'ZInterpretationID', 'PositionTransformationID'):
                v = self._int(k)
                if v is not None:
                    d[k] = v
        if self.cls == 'TDSpectralTransformation' and self.payload is not None:
            t = self.payload.find('SpectralTransformationType')
            d['SpectralTransformationType'] = int(t.scalar()) if t is not None else None
        if self.cls == 'TDSpectralInterpretation' and self.payload is not None:
            t = self.payload.find('ExcitationWaveLength')
            d['ExcitationWaveLength'] = float(t.scalar()) if t is not None else None
        return d

    def graph(self, max_values=None):
        """Return array (SizeX, SizeY, SizeGraph) for a TDGraph."""
        p = self.payload
        leaf = p.path('GraphData', 'Data')
        dtype = DATATYPE[int(p.path('GraphData', 'DataType').scalar())]
        sx, sy, sg = self._int('SizeX'), self._int('SizeY'), self._int('SizeGraph')
        n = sx * sy * sg
        if max_values is not None and n > max_values:
            raise ValueError('graph too large (%d values)' % n)
        flat = np.frombuffer(leaf.raw(), dtype)
        if flat.size != n:
            raise ValueError('graph size mismatch %d vs %d' % (flat.size, n))
        inv = p.find('DataFieldInverted')
        if inv is not None and bool(inv.scalar()):
            return flat.reshape((sg, sx, sy), order='F').transpose(1, 2, 0)
        return flat.reshape((sg, sy, sx), order='F').transpose(2, 1, 0)

    def image(self):
        p = self.payload
        leaf = p.path('ImageData', 'Data')
        dtype = DATATYPE[int(p.path('ImageData', 'DataType').scalar())]
        sx, sy = self._int('SizeX'), self._int('SizeY')
        flat = np.frombuffer(leaf.raw(), dtype)
        inv = p.find('ImageDataIsInverted')
        if inv is not None and bool(inv.scalar()):
            return flat.reshape((sx, sy), order='F')
        return flat.reshape((sy, sx), order='F').T

    def text(self):
        """Plain text of a TDText object (legacy RTF stream), best effort."""
        import re
        st = self.tag.find('TDStream')
        if st is None or st.find('StreamData') is None:
            return None
        rtf = st.find('StreamData').raw().decode('windows-1252', 'replace')
        body = re.sub(r"\\'([0-9a-fA-F]{2})", lambda m: chr(int(m.group(1), 16)), rtf)
        body = re.sub(r'\\par[d]? ?', '\n', body)
        body = re.sub(r'\\tab ?', '\t', body)
        body = re.sub(r'\\[a-zA-Z]+-?[0-9]* ?', '', body)
        body = body.replace('{', '').replace('}', '')
        return body.strip()

    def wavenumber_axis(self):
        """Raman shift (rel. 1/cm) for a TDGraph, or None if not resolvable."""
        sg = self._int('SizeGraph')
        xt = self.project.by_id.get(self._int('XTransformationID'))
        xi = self.project.by_id.get(self._int('XInterpretationID'))
        if xt is None or xt.payload is None:
            return None
        idx = np.arange(sg, dtype=float)
        p = xt.payload
        if xt.cls == 'TDSpectralTransformation':
            stt = int(p.find('SpectralTransformationType').scalar())
            g = lambda k: float(p.find(k).scalar())
            if stt == 1:
                nC, LambdaC, Gamma, Delta = g('nC'), g('LambdaC'), g('Gamma'), g('Delta')
                m, d, x, f = g('m'), g('d'), g('x'), g('f')
                alpha = np.arcsin(LambdaC * m / d / (2 * np.cos(Gamma / 2))) - Gamma / 2
                hn = x * (nC - idx) - f * np.sin(Delta)
                beta = Gamma + alpha - Delta - np.arctan2(hn, f * np.cos(Delta))
                lam = d / m * (np.sin(alpha) + np.sin(beta))
            elif stt == 0:
                poly = np.asarray(p.find('Polynom').value(), float)[:3]
                lam = sum(c * idx ** k for k, c in enumerate(poly))
            elif stt == 2:
                coef = np.asarray(p.find('FreePolynom').value(), float)
                order = min(int(p.find('FreePolynomOrder').scalar()), coef.size - 1)
                b0, b1 = g('FreePolynomStartBin'), g('FreePolynomStopBin')
                b1 = max(b0, b1)
                poly = lambda z: sum(coef[k] * np.asarray(z, float) ** k for k in range(order + 1))
                lam = np.clip(idx, b0, b1)
                lam = poly(lam)
            else:
                return None
        else:
            return None
        if xi is None or xi.payload is None or xi.payload.find('ExcitationWaveLength') is None:
            return None
        ex = float(xi.payload.find('ExcitationWaveLength').scalar())
        return 1e7 * (1.0 / ex - 1.0 / lam)


def inventory(path):
    pr = Project(path)
    try:
        return {'file': Path(path).name, 'magic': pr.magic.decode('ascii', 'replace'),
                'n_data': len(pr.data), 'objects': [d.summary() for d in pr.data]}
    finally:
        pr.close()


def extract_small(path, out_npz, max_pixels=64):
    """Save every TDGraph with SizeX*SizeY <= max_pixels (single spectra, cluster
    averages, small line scans) with its Raman-shift axis, plus TDText captions."""
    pr = Project(path)
    arrays, meta = {}, []
    try:
        for d in pr.data:
            s = d.summary()
            if d.cls == 'TDGraph' and s.get('SizeX', 0) * s.get('SizeY', 0) <= max_pixels:
                try:
                    g = np.asarray(d.graph(), dtype=np.float64)
                    ax = d.wavenumber_axis()
                except Exception as e:
                    meta.append(dict(s, error=repr(e)))
                    continue
                key = 'g%d' % d.id
                arrays[key] = g.reshape(-1, g.shape[-1])
                if ax is not None:
                    arrays[key + '_axis'] = ax
                meta.append(dict(s, key=key))
            elif d.cls == 'TDText':
                try:
                    meta.append(dict(s, text=d.text()))
                except Exception as e:
                    meta.append(dict(s, error=repr(e)))
    finally:
        pr.close()
    np.savez_compressed(out_npz, **arrays)
    Path(str(out_npz) + '.json').write_text(json.dumps(meta, indent=1))
    return meta


def axes(path):
    """Full-precision Raman-shift axis summary for every TDGraph (maps and spectra)."""
    pr = Project(path)
    out = []
    try:
        texts = {d.caption: d for d in pr.data if d.cls == 'TDText'}
        for d in pr.data:
            if d.cls != 'TDGraph':
                continue
            s = d.summary()
            try:
                ax = d.wavenumber_axis()
            except Exception as e:
                ax = None
                s['axis_error'] = repr(e)
            if ax is not None:
                s['axis_first_repr'] = repr(float(ax[0]))
                s['axis_last'] = float(ax[-1])
                s['axis_sha256'] = __import__('hashlib').sha256(np.asarray(ax, '<f8').tobytes()).hexdigest()
            xt = pr.by_id.get(d._int('XTransformationID'))
            if xt is not None and xt.payload is not None:
                params = {}
                for c in xt.payload.children:
                    if c.type in (2, 5) and c.end - c.start <= 256:
                        v = c.value()
                        params[c.name] = v.tolist() if isinstance(v, np.ndarray) else v
                s['xtransform'] = params
            base = d.caption.rsplit('--Spec.Data', 1)[0] if d.caption else None
            t = texts.get((base or '') + '--Information')
            if t is not None:
                try:
                    s['info_text'] = t.text()
                except Exception:
                    pass
            out.append(s)
    finally:
        pr.close()
    return {'file': Path(path).name, 'graphs': out}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('files', nargs='+')
    ap.add_argument('--out', required=True, help='JSON output path (inventory) or directory (--extract)')
    ap.add_argument('--extract', action='store_true', help='extract small TDGraphs and texts per file')
    ap.add_argument('--max-pixels', type=int, default=64)
    ap.add_argument('--axes', action='store_true', help='full-precision axes of all TDGraphs')
    a = ap.parse_args()
    if a.axes:
        res = []
        for f in a.files:
            try:
                res.append(axes(f))
            except Exception as e:
                res.append({'file': Path(f).name, 'error': repr(e)})
            print(Path(f).name, flush=True)
        Path(a.out).write_text(json.dumps(res, indent=1))
        return
    if a.extract:
        out = Path(a.out)
        out.mkdir(parents=True, exist_ok=True)
        for f in a.files:
            stem = Path(f).name.replace(' ', '_')
            try:
                meta = extract_small(f, out / (stem + '.npz'), a.max_pixels)
                print(stem, len(meta), flush=True)
            except Exception as e:
                print(stem, 'ERROR', repr(e), flush=True)
        return
    res = []
    for f in a.files:
        try:
            res.append(inventory(f))
        except Exception as e:  # report and continue; never crash the batch
            res.append({'file': Path(f).name, 'error': repr(e)})
        print(res[-1]['file'], res[-1].get('n_data', res[-1].get('error')), flush=True)
    Path(a.out).write_text(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
