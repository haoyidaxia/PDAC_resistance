import csv, gzip, json, struct, tarfile
from pathlib import Path

ROOT = Path(r"D:\study\bioinformatics\resource\PDAC_resis\data\meta_re\MR_actual_20261020")
archive = ROOT / "downloads/cis-eQTL-SMR_20191212.tar.gz"
with tarfile.open(archive) as tar:
    members = tar.getmembers()
    epi = gzip.decompress(tar.extractfile(members[0]).read()).decode().splitlines()
    probe = [i for i, s in enumerate(epi) if s.split()[1] == "ENSG00000118898"]
    assert len(probe) == 1
    probe = probe[0]
    f = gzip.GzipFile(fileobj=tar.extractfile(members[2]))
    header = struct.unpack("<16i", f.read(64))
    assert header[0] == 3 and header[3] == len(epi)
    nval = struct.unpack("<Q", f.read(8))[0]
    ncol = 2 * header[3] + 1
    cols = struct.unpack("<" + str(ncol) + "Q", f.read(ncol * 8))
    a, b, c = cols[2*probe:2*probe+3]
    assert b-a == c-b and c <= nval
    base = 72+ncol*8
    f.seek(base+4*a)
    idx = struct.unpack("<"+str(c-a)+"I", f.read(4*(c-a)))
    assert idx[:b-a] == idx[b-a:]
    f.seek(base+4*nval+4*a)
    val = struct.unpack("<"+str(c-a)+"f", f.read(4*(c-a)))
    print("Read PPL effects:", b-a, flush=True)
    # Consume the remaining gzip stream to verify its CRC.
    while f.read(8*1024*1024):
        pass
    wanted = {v:i for i,v in enumerate(idx[:b-a])}
    snps = {}
    with gzip.GzipFile(fileobj=tar.extractfile(members[1])) as esi:
        for i, line in enumerate(esi):
            if i in wanted:
                snps[i] = line.decode().split()
    assert len(snps) == b-a
    out = ROOT/"regional_data/PPL_eqtlgen_full_GRCh37.csv"
    with out.open("w", newline="") as w:
        writer = csv.writer(w)
        writer.writerow(["chr","rsid","pos37","effect_allele","other_allele","eaf","beta","se"])
        for j, i in enumerate(idx[:b-a]):
            s = snps[i]
            writer.writerow([s[0],s[1],s[3],s[4],s[5],s[6],val[j],val[b-a+j]])
    (ROOT/"regional_data/PPL_eqtlgen_extraction.json").write_text(json.dumps({
        "archive":str(archive),"probe_index_zero_based":probe,"probe":epi[probe],
        "snp_records":b-a,"format":3,"all_cis_associations_no_p_filter":True,
        "source":"https://www.eqtlgen.org/cis-eqtls.html",
        "effect_scale":"standardized beta reconstructed from Z, AF, and per-association N by eQTLGen",
        "besd_gzip_crc_verified":True
    },indent=2))
    print(out, flush=True)
