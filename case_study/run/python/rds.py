"""Minimal reader for R .rds files (XDR serialization), enough for the case-study results:
lists, vectors, matrices, data frames, xts objects, igraph objects and saved rugarch fits."""

import gzip, bz2, lzma, struct

class Reader:
    def __init__(self, b): self.b, self.i, self.refs = b, 0, []
    def int(self):
        v = struct.unpack('>i', self.b[self.i:self.i+4])[0]; self.i += 4; return v
    def dbl(self, n):
        v = struct.unpack('>%dd' % n, self.b[self.i:self.i+8*n]); self.i += 8*n; return list(v)
    def raw(self, n):
        v = self.b[self.i:self.i+n]; self.i += n; return v
    def read_bc1(self, reps):
        code = self.item()
        n = self.int()
        for _ in range(n):
            typ = self.int()
            if typ == 21:
                self.read_bc1(reps)
            elif typ in (6, 2, 244, 243, 240, 239):
                self.read_bc_lang(typ, reps)
            else:
                self.item()
        return Vec([], None)
    def read_bc_lang(self, typ, reps):
        if typ == 243:
            return reps[self.int()]
        if typ in (244, 6, 2, 240, 239):
            pos = -1; hasattr_ = False
            if typ == 244:
                pos = self.int(); typ = self.int()
            if typ in (240, 239):
                hasattr_ = True
            if hasattr_:
                self.item()
            self.item()  # tag
            node = Vec([], None)
            if pos >= 0: reps[pos] = node
            self.read_bc_lang(self.int(), reps)
            self.read_bc_lang(self.int(), reps)
            return node
        return self.item()
    def length(self):
        n = self.int()
        if n == -1: n = (self.int() << 32) + self.int()
        return n
    def item(self):
        flags = self.int(); t = flags & 0xFF
        has_attr, has_tag = flags & (1 << 9), flags & (1 << 10)
        if t == 254: return None
        if t in (242, 241, 253, 251, 252, 250): return None
        if t == 255:
            idx = flags >> 8
            if idx == 0: idx = self.int()
            return self.refs[idx-1]
        if t == 1:   # symbol
            s = self.item(); self.refs.append(s); return s
        if t in (249, 248, 247):  # namespace / package / persistent
            self.int(); n = self.int(); v = [self.item() for _ in range(n)]
            self.refs.append(v); return v
        if t == 4:   # environment
            self.int(); env = {}; self.refs.append(env)
            self.item(); self.item(); self.item(); self.item()
            return env
        if t in (2, 6, 239, 240, 3, 5, 17):  # pairlists, closures, promises, dots
            attr = self.item() if has_attr else None
            tag = self.item() if has_tag else None
            car = self.item(); cdr = self.item()
            out = [(tag, car)]
            if isinstance(cdr, PL): out += cdr.items
            return PL(out)
        if t == 9:   # CHARSXP
            n = self.int()
            return None if n == -1 else self.raw(n).decode('utf-8', 'replace')
        if t == 238:  # ALTREP
            info = self.item(); state = self.item(); attr = self.item()
            cls = info.items[0][1] if isinstance(info, PL) else None
            if cls == 'compact_intseq':
                n, s, inc = state[0], state[1], state[2]
                return Vec([int(s + k*inc) for k in range(int(n))], attr)
            if cls == 'compact_realseq':
                n, s, inc = state[0], state[1], state[2]
                return Vec([s + k*inc for k in range(int(n))], attr)
            if cls in ('wrap_real', 'wrap_integer', 'wrap_string', 'wrap_logical'):
                return state.items[0][1] if isinstance(state, PL) else state
            if cls == 'deferred_string':
                return state.items[0][1] if isinstance(state, PL) else state
            return state
        if t == 21:  # byte code
            nreps = self.int(); reps = [None] * nreps
            obj = self.read_bc1(reps)
            attr = self.item() if has_attr else None
            return obj
        if t == 22:  # external pointer: protected value, tag, attributes
            obj = Vec([], None); self.refs.append(obj)
            self.item(); self.item()
            obj.attr = self.item() if has_attr else None
            return obj
        if t == 23:  # weak reference
            obj = Vec([], None); self.refs.append(obj)
            obj.attr = self.item() if has_attr else None
            return obj
        if t in (10, 13):
            n = self.length(); v = [self.int() for _ in range(n)]
            v = [None if x == -2147483648 else x for x in v]
        elif t == 14:
            n = self.length(); v = self.dbl(n)
        elif t == 15:
            n = self.length(); v = self.dbl(2*n)
        elif t in (16, 19, 20):
            n = self.length(); v = [self.item() for _ in range(n)]
        elif t == 24:
            n = self.length(); v = self.raw(n)
        elif t == 25:  # S4
            v = None
        else:
            raise ValueError('unsupported SEXP type %d at %d' % (t, self.i))
        attr = self.item() if has_attr else None
        return Vec(v, attr)

class PL:
    def __init__(self, items): self.items = items
    def get(self, k):
        for tag, v in self.items:
            if tag == k: return v

class Vec(list):
    def __init__(self, v, attr=None):
        super().__init__(v if v is not None else []); self.attr = attr
    def names(self):
        return self.attr.get('names') if isinstance(self.attr, PL) else None
    def __getitem__(self, k):
        if isinstance(k, str):
            nm = self.names(); return list.__getitem__(self, list(nm).index(k))
        return list.__getitem__(self, k)

def read_rds(path):
    b = open(path, 'rb').read()
    if b[:2] == b'\x1f\x8b': b = gzip.decompress(b)
    elif b[:3] == b'BZh': b = bz2.decompress(b)
    elif b[:5] == b'\xfd7zXZ': b = lzma.decompress(b)
    assert b[:2] == b'X\n', b[:2]
    r = Reader(b); r.i = 2
    ver = r.int(); r.int(); r.int()
    if ver == 3: n = r.int(); r.raw(n)
    return r.item()
