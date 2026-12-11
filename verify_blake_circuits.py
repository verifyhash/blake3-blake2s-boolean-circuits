#!/usr/bin/env python3
import hashlib, json, math, os, random, struct

def _primes(n):
    ps, x = [], 2
    while len(ps) < n:
        if all(x % p != 0 for p in ps): ps.append(x)
        x += 1
    return ps
IV = [math.isqrt(p << 64) & 0xffffffff for p in _primes(8)]
B3_PERM = [2,6,3,10,7,0,4,13,1,11,12,5,9,14,15,8]
B2S_SIGMA = [
    [0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15],[14,10,4,8,9,15,13,6,1,12,0,2,11,7,5,3],
    [11,8,12,0,5,2,15,13,10,14,3,6,7,1,9,4],[7,9,3,1,13,12,11,14,2,6,5,10,4,0,15,8],
    [9,0,5,7,2,4,10,15,14,1,11,12,6,8,3,13],[2,12,6,10,0,11,8,3,4,13,7,5,15,14,1,9],
    [12,5,1,15,14,13,4,10,0,7,6,3,9,2,8,11],[13,11,7,14,12,1,3,9,5,0,15,4,8,6,2,10],
    [6,15,14,9,11,3,0,8,12,2,13,7,1,4,10,5],[10,2,8,4,7,6,1,5,15,11,9,14,3,12,13,0],
]

def _g(v, a, b, c, d, mx, my):
    r = lambda x, n: ((x >> n) | (x << (32 - n))) & 0xffffffff
    v[a] = (v[a]+v[b]+mx)&0xffffffff; v[d] = r(v[d]^v[a],16)
    v[c] = (v[c]+v[d])&0xffffffff;    v[b] = r(v[b]^v[c],12)
    v[a] = (v[a]+v[b]+my)&0xffffffff; v[d] = r(v[d]^v[a],8)
    v[c] = (v[c]+v[d])&0xffffffff;    v[b] = r(v[b]^v[c],7)

def b3_ref(cv, m, cl, ch, bl, fl):
    v = list(cv) + list(IV[:4]) + [cl, ch, bl, fl]; cm = list(m)
    for r in range(7):
        _g(v,0,4,8,12,cm[0],cm[1]); _g(v,1,5,9,13,cm[2],cm[3]); _g(v,2,6,10,14,cm[4],cm[5]); _g(v,3,7,11,15,cm[6],cm[7])
        _g(v,0,5,10,15,cm[8],cm[9]); _g(v,1,6,11,12,cm[10],cm[11]); _g(v,2,7,8,13,cm[12],cm[13]); _g(v,3,4,9,14,cm[14],cm[15])
        if r < 6: cm = [cm[i] for i in B3_PERM]
    return [v[i]^v[i+8] for i in range(8)]

def b2s_ref(h, m, t0, t1, f0):
    v = list(h) + [IV[0],IV[1],IV[2],IV[3],IV[4]^t0,IV[5]^t1,IV[6]^f0,IV[7]]
    for r in range(10):
        s = B2S_SIGMA[r]
        _g(v,0,4,8,12,m[s[0]],m[s[1]]); _g(v,1,5,9,13,m[s[2]],m[s[3]]); _g(v,2,6,10,14,m[s[4]],m[s[5]]); _g(v,3,7,11,15,m[s[6]],m[s[7]])
        _g(v,0,5,10,15,m[s[8]],m[s[9]]); _g(v,1,6,11,12,m[s[10]],m[s[11]]); _g(v,2,7,8,13,m[s[12]],m[s[13]]); _g(v,3,4,9,14,m[s[14]],m[s[15]])
    return [h[i]^v[i]^v[i+8] for i in range(8)]

def parse_slp(path, in_names):
    wid = {nm: i for i, nm in enumerate(in_names)}; nin = len(in_names)
    gates, cnt = [], {"AND":0,"XOR":0,"XNOR":0}
    gd, ad = [0]*nin, [0]*nin; inslp = False
    with open(path) as f:
        for raw in f:
            s = raw.strip()
            if not s or s.startswith("#"): continue
            if s == "begin SLP": inslp = True; continue
            if s == "end SLP": inslp = False; continue
            if not inslp: continue
            op, dst, a, b = s.split()
            assert op in cnt and dst not in wid
            ia, ib = wid[a], wid[b]; wid[dst] = nin + len(gates)
            gates.append((op, ia, ib)); cnt[op] += 1
            gd.append(max(gd[ia], gd[ib]) + 1)
            ad.append(max(ad[ia], ad[ib]) + (1 if op == "AND" else 0))
    oids = [wid[f"y{i+1}"] for i in range(256)]
    live = set(oids)
    for i in range(len(gates)-1, -1, -1):
        if (nin+i) in live: live.add(gates[i][1]); live.add(gates[i][2])
    assert sum(1 for i in range(len(gates)) if (nin+i) not in live) == 0
    return nin, gates, oids, cnt, max(gd[o] for o in oids), max(ad[o] for o in oids)

def ev(nin, gates, oids, in_bits):
    n = len(in_bits); mask = (1 << n) - 1; vals = [0]*(nin + len(gates))
    for i in range(nin):
        v = 0
        for k in range(n):
            if in_bits[k][i]: v |= (1 << k)
        vals[i] = v
    for i, (op, a, b) in enumerate(gates):
        if op == "AND": vals[nin+i] = vals[a] & vals[b]
        elif op == "XOR": vals[nin+i] = vals[a] ^ vals[b]
        else: vals[nin+i] = (vals[a] ^ vals[b]) ^ mask
    return [[sum((((vals[oids[w*32+b]]>>k)&1)<<b) for b in range(32)) for w in range(8)] for k in range(n)]

def main():
    # Official BLAKE3 empty-input test vector cross-check on b3_ref!
    assert struct.pack("<8I", *b3_ref(IV, [0]*16, 0, 0, 0, 11)).hex() == "af1349b9f5f9a1a6a0404dea36dcc9499bcb25c9adc112b7cc9a93cae41f3262"
    root = os.path.dirname(os.path.abspath(__file__))
    idx = json.load(open(os.path.join(root, "circuits", "index.json")))
    rng = random.Random(0xB1A4E3)
    for row in idx["circuits"]:
        fam, fixed = row["family"], row["fixed"]
        if fam == "blake3":
            in_names = [f"x{i+1}" for i in range(512)] if fixed else [f"cv{i+1}" for i in range(256)] + [f"x{i+1}" for i in range(512)] + [f"p{i+1}" for i in range(128)]
        else:
            in_names = [f"x{i+1}" for i in range(512)] if fixed else [f"h{i+1}" for i in range(256)] + [f"x{i+1}" for i in range(512)] + [f"c{i+1}" for i in range(64)] + ["f0"]
        nin, gates, oids, cnt, gd, ad = parse_slp(os.path.join(root, row["file"]), in_names)
        tot = sum(cnt.values())
        assert (nin, tot, cnt["AND"], cnt["XOR"], cnt["XNOR"], gd, ad) == (row["inputs"], row["total_gates"], row["and_gates"], row["xor_gates"], row["xnor_gates"], row["gate_depth"], row["and_depth"])
        ibits, refs = [], []
        for k in range(128):
            raw = bytes(range(64)) if k == 0 else (b"\x00"*64 if k == 1 else bytes(rng.getrandbits(8) for _ in range(64)))
            m = list(struct.unpack("<16I", raw))
            if fam == "blake3":
                if fixed:
                    cv, cl, ch, bl, fl = list(IV), 0, 0, 64, 11
                    bits = [(m[w]>>b)&1 for w in range(16) for b in range(32)]
                else:
                    cv = list(IV) if k == 0 else [rng.getrandbits(32) for _ in range(8)]
                    cl, ch, bl, fl = (0,0,0,11) if k == 0 else (rng.getrandbits(32), rng.getrandbits(32), rng.getrandbits(32), rng.getrandbits(32))
                    if k == 0: m = [0]*16
                    bits = [(cv[w]>>b)&1 for w in range(8) for b in range(32)] + [(m[w]>>b)&1 for w in range(16) for b in range(32)] + [(cl>>b)&1 for b in range(32)] + [(ch>>b)&1 for b in range(32)] + [(bl>>b)&1 for b in range(32)] + [(fl>>b)&1 for b in range(32)]
                refs.append(b3_ref(cv, m, cl, ch, bl, fl)); ibits.append(bits)
            else:
                if fixed:
                    h = list(IV); h[0] ^= 0x01010020
                    ref = b2s_ref(h, m, 64, 0, 0xffffffff)
                    assert struct.pack("<8I", *ref) == hashlib.blake2s(raw).digest()
                    bits = [(m[w]>>b)&1 for w in range(16) for b in range(32)]
                else:
                    h = [rng.getrandbits(32) for _ in range(8)]
                    t0v, t1v, f0b = rng.getrandbits(32), rng.getrandbits(32), rng.getrandbits(1)
                    ref = b2s_ref(h, m, t0v, t1v, 0xffffffff if f0b else 0)
                    bits = [(h[w]>>b)&1 for w in range(8) for b in range(32)] + [(m[w]>>b)&1 for w in range(16) for b in range(32)] + [(t0v>>b)&1 for b in range(32)] + [(t1v>>b)&1 for b in range(32)] + [f0b]
                refs.append(ref); ibits.append(bits)
        assert ev(nin, gates, oids, ibits) == refs
        mut = list(gates); mid = len(mut) - 1; op, ia, ib = mut[mid]
        mut[mid] = ("XNOR" if op == "XOR" else "XOR", ia, ib)
        assert ev(nin, mut, oids, ibits[:4]) != refs[:4]
        print(f"[PASS] {row['name']:28s}: {tot:6d}g ({cnt['AND']:5d}A, 0 NOT) | GD={gd:4d} | AD={ad:4d} | 128/128 + mutation OK")
    print(f"ALL {len(idx['circuits'])} BLAKE3 & BLAKE2s CIRCUITS VERIFIED.")
if __name__ == "__main__": main()
