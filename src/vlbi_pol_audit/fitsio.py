"""Lector FITS mínimo (solo numpy) para UVFITS de 'random groups' y tablas binarias AIPS AN.

Motivo: evitar astropy en el núcleo (máquinas con poca RAM / sin wheels). Cubre exactamente lo que
usan los productos EHT (BITPIX=-32, grupos aleatorios, tabla AIPS AN). Si astropy está instalado,
`io.read_uvfits(..., backend="astropy")` permite contrastar (lo hace un test).
Formato: FITS Standard 4.0 (bloques de 2880 bytes, big-endian)."""
import numpy as np

BLOCK = 2880
_TFORM = {"L": ("i1", 1), "B": ("u1", 1), "I": (">i2", 2), "J": (">i4", 4), "K": (">i8", 8),
          "E": (">f4", 4), "D": (">f8", 8), "A": ("S", 1)}


def _read_header(fh):
    cards = []
    while True:
        blk = fh.read(BLOCK)
        if len(blk) < BLOCK:
            raise EOFError("FITS truncado")
        for k in range(0, BLOCK, 80):
            cards.append(blk[k:k + 80].decode("ascii", "replace"))
        if any(c.startswith("END     ") or c.rstrip() == "END" for c in cards[-36:]):
            break
    hdr, order = {}, []
    for c in cards:
        key = c[:8].strip()
        if key == "END":
            break
        if c[8:10] != "= ":
            continue
        val = c[10:]
        if val.strip().startswith("'"):
            s = val.strip()[1:]
            v = s[: s.find("'")].rstrip() if "'" in s else s
        else:
            v = val.split("/")[0].strip()
            if v in ("T", "F"):
                v = v == "T"
            else:
                try:
                    v = int(v)
                except ValueError:
                    try:
                        v = float(v.replace("D", "E"))
                    except ValueError:
                        pass
        if key in hdr:  # claves repetidas (p.ej. PTYPE iguales no ocurre; DATE sí en PTYPE con índice distinto)
            key = f"{key}__{order.count(key)}"
        hdr[key] = v
        order.append(key)
    return hdr


def _skip(fh, nbytes):
    pad = (-nbytes) % BLOCK
    fh.seek(nbytes + pad, 1)


def read_random_groups(path):
    """Devuelve (header, params: dict nombre->lista de arrays (por si se repite), data: ndarray float32
    con forma (GCOUNT, NAXIS2..NAXISn invertido a orden C), extensiones: dict EXTNAME->(header, bytes))."""
    with open(path, "rb") as fh:
        h = _read_header(fh)
        if not h.get("GROUPS", False):
            raise ValueError("No es un FITS de grupos aleatorios (UVFITS)")
        if h["BITPIX"] != -32:
            raise ValueError(f"BITPIX {h['BITPIX']} no soportado (se espera -32)")
        naxis = h["NAXIS"]
        dims = [h[f"NAXIS{i}"] for i in range(2, naxis + 1)]
        pcount, gcount = h["PCOUNT"], h["GCOUNT"]
        gsize = pcount + int(np.prod(dims))
        raw = np.frombuffer(fh.read(4 * gsize * gcount), dtype=">f4").reshape(gcount, gsize)
        fh.seek((-(4 * gsize * gcount)) % BLOCK, 1)
        params = {}
        for i in range(1, pcount + 1):
            name = h[f"PTYPE{i}"].strip()
            val = raw[:, i - 1].astype(np.float64) * float(h.get(f"PSCAL{i}", 1.0)) + float(h.get(f"PZERO{i}", 0.0))
            params.setdefault(name, []).append(val)
        data = raw[:, pcount:].astype(np.float32).reshape([gcount] + dims[::-1])
        ext = {}
        while True:
            try:
                eh = _read_header(fh)
            except EOFError:
                break
            nbytes = abs(eh.get("BITPIX", 8)) // 8 * int(np.prod([eh.get(f"NAXIS{i}", 0) for i in range(1, eh.get("NAXIS", 0) + 1)] or [0])) + eh.get("PCOUNT", 0)
            buf = fh.read(nbytes)
            fh.seek((-nbytes) % BLOCK, 1)
            ext[str(eh.get("EXTNAME", f"EXT{len(ext)}")).strip()] = (eh, buf)
    return h, params, data, ext


def parse_bintable(eh, buf):
    """Parsea una BINTABLE a dict columna->ndarray (sin heap / columnas de longitud variable)."""
    nrows, rowlen, ncols = eh["NAXIS2"], eh["NAXIS1"], eh["TFIELDS"]
    fields, off = [], 0
    for i in range(1, ncols + 1):
        tf = eh[f"TFORM{i}"].strip()
        rep = int(tf[:-1]) if len(tf) > 1 else 1
        code = tf[-1]
        if code not in _TFORM:
            raise ValueError(f"TFORM {tf} no soportado")
        dt, size = _TFORM[code]
        name = eh[f"TTYPE{i}"].strip()
        if code == "A":
            fields.append((name, f"S{rep}", off)); off += rep
        else:
            fields.append((name, (dt, (rep,)) if rep > 1 else dt, off)); off += size * rep
    if off != rowlen:
        raise ValueError(f"longitud de fila inconsistente ({off} != {rowlen})")
    dtype = np.dtype({"names": [f[0] for f in fields], "formats": [f[1] for f in fields], "offsets": [f[2] for f in fields],
                      "itemsize": rowlen})
    arr = np.frombuffer(buf[: nrows * rowlen], dtype=dtype)
    out = {}
    for name in arr.dtype.names:
        col = arr[name]
        out[name] = np.char.strip(col.astype(str)) if col.dtype.kind == "S" else col.astype(col.dtype.newbyteorder("="))
    return out
