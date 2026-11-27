#!/usr/bin/env python3
"""Export a Zotero collection (metadata, PDFs, extracted text) into a plain folder.

Usage: python export_zotero.py [--library Octopus] [--collection smelling] [--out DIR]
Output: DIR/INDEX.md, DIR/references.bib, DIR/pdf/<citekey>.pdf, DIR/txt/<citekey>.txt
"""
import argparse
import re
import shutil
import sqlite3
import subprocess
import tempfile
import unicodedata
from pathlib import Path

BIB_TYPES = {
    "journalArticle": "article",
    "conferencePaper": "inproceedings",
    "book": "book",
    "bookSection": "incollection",
    "thesis": "phdthesis",
    "report": "techreport",
}


def ascii_word(s):
    s = unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode()
    return re.sub(r"[^A-Za-z0-9]", "", s)


def open_db(zotero_dir):
    tmp = Path(tempfile.mkdtemp()) / "zotero.sqlite"
    shutil.copy2(zotero_dir / "zotero.sqlite", tmp)
    return sqlite3.connect(tmp), tmp.parent


def find_collections(db, library, collection):
    if library:
        row = db.execute("select libraryID from groups where name=?", (library,)).fetchone()
        if not row:
            raise SystemExit(f"group library '{library}' not found")
        lib = row[0]
    else:
        lib = db.execute("select libraryID from libraries where type='user'").fetchone()[0]
    row = db.execute(
        "select collectionID from collections where libraryID=? and collectionName=?", (lib, collection)
    ).fetchone()
    if not row:
        raise SystemExit(f"collection '{collection}' not found in library {library or 'My Library'}")
    ids, todo = [], [row[0]]
    while todo:
        cid = todo.pop()
        ids.append(cid)
        todo += [r[0] for r in db.execute("select collectionID from collections where parentCollectionID=?", (cid,))]
    return ids


def load_items(db, coll_ids, zotero_dir):
    q = f"""select distinct i.itemID, i.key, t.typeName from collectionItems ci
            join items i on ci.itemID=i.itemID join itemTypes t on i.itemTypeID=t.itemTypeID
            where ci.collectionID in ({','.join('?' * len(coll_ids))})
            and i.itemID not in (select itemID from deletedItems)
            and t.typeName not in ('attachment','note','annotation')"""
    items = []
    for iid, key, typ in db.execute(q, coll_ids).fetchall():
        fields = dict(db.execute(
            """select f.fieldName, v.value from itemData d join fields f on d.fieldID=f.fieldID
               join itemDataValues v on d.valueID=v.valueID where d.itemID=?""", (iid,)))
        creators = db.execute(
            """select c.firstName, c.lastName, ct.creatorType from itemCreators ic
               join creators c on ic.creatorID=c.creatorID join creatorTypes ct on ic.creatorTypeID=ct.creatorTypeID
               where ic.itemID=? order by ic.orderIndex""", (iid,)).fetchall()
        authors = [(f, l) for f, l, t in creators if t == "author"] or [(f, l) for f, l, _ in creators]
        pdfs = []
        for akey, path in db.execute(
            """select ai.key, a.path from itemAttachments a join items ai on a.itemID=ai.itemID
               where a.parentItemID=? and a.contentType='application/pdf'
               and a.itemID not in (select itemID from deletedItems)""", (iid,)):
            if not path:
                continue
            p = zotero_dir / "storage" / akey / path[8:] if path.startswith("storage:") else Path(path)
            if p.exists():
                pdfs.append(p)
        date = fields.get("date", "")
        items.append(dict(key=key, type=typ, fields=fields, authors=authors, pdfs=pdfs,
                          year=date[:4] if date[:4].isdigit() else ""))
    return items


def assign_citekeys(items):
    seen = {}
    for it in sorted(items, key=lambda x: (x["year"], x["fields"].get("title", ""))):
        last = ascii_word(it["authors"][0][1]) if it["authors"] else "Anon"
        words = [w for w in re.findall(r"[A-Za-z]+", it["fields"].get("title", "")) if len(w) > 3]
        base = f"{last}{it['year']}{words[0].capitalize() if words else ''}"
        n = seen.get(base, 0)
        seen[base] = n + 1
        it["citekey"] = base if n == 0 else f"{base}{chr(ord('a') + n)}"


def tex_escape(s):
    return re.sub(r"([&%#])", r"\\\1", s)


def bibtex(it):
    f = it["fields"]
    typ = BIB_TYPES.get(it["type"], "misc")
    entry = {
        "author": " and ".join(f"{l}, {fn}" if fn else l for fn, l in it["authors"]),
        "title": "{" + f.get("title", "") + "}",
        "year": it["year"],
        "journal": f.get("publicationTitle") if typ == "article" else None,
        "booktitle": f.get("proceedingsTitle") or f.get("conferenceName") or (f.get("publicationTitle") if typ in ("inproceedings", "incollection") else None),
        "volume": f.get("volume"),
        "number": f.get("issue"),
        "pages": f.get("pages"),
        "publisher": f.get("publisher") or f.get("repository"),
        "school": f.get("university"),
        "doi": f.get("DOI"),
        "url": f.get("url"),
    }
    lines = [f"@{typ}{{{it['citekey']},"]
    for k, v in entry.items():
        if v:
            v = v if k in ("doi", "url") else tex_escape(v)
            lines.append(f"  {k} = {{{v}}},")
    return "\n".join(lines) + "\n}\n"


def index_entry(it, out):
    f = it["fields"]
    names = ", ".join(f"{l} {fn[:1]}".strip() for fn, l in it["authors"][:6])
    if len(it["authors"]) > 6:
        names += " et al."
    venue = f.get("publicationTitle") or f.get("proceedingsTitle") or f.get("repository") or ""
    lines = [f"## {it['citekey']}", f"{names} ({it['year']}). {f.get('title', '')}. {venue}".rstrip()]
    if f.get("DOI"):
        lines.append(f"- doi: {f['DOI']}")
    for p in it["files"]:
        lines.append(f"- pdf: {p.relative_to(out)}")
        txt = out / "txt" / (p.stem + ".txt")
        if txt.exists():
            lines.append(f"- txt: {txt.relative_to(out)}")
    if not it["files"]:
        lines.append("- no PDF in Zotero")
    lines.append(f"- zotero key: {it['key']}")
    if f.get("abstractNote"):
        lines.append("\n" + " ".join(f["abstractNote"].split()))
    return "\n".join(lines) + "\n"


def sync_file(src, dst):
    if not dst.exists() or dst.stat().st_size != src.stat().st_size or dst.stat().st_mtime < src.stat().st_mtime:
        shutil.copy2(src, dst)
        return True
    return False


def main():
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser()
    ap.add_argument("--library", default="Octopus", help="group library name, empty for My Library")
    ap.add_argument("--collection", default="smelling")
    ap.add_argument("--out", type=Path, default=here / "zotero_smelling")
    ap.add_argument("--zotero-dir", type=Path, default=Path.home() / "Zotero")
    args = ap.parse_args()

    db, tmpdir = open_db(args.zotero_dir)
    try:
        items = load_items(db, find_collections(db, args.library, args.collection), args.zotero_dir)
    finally:
        db.close()
        shutil.rmtree(tmpdir)
    assign_citekeys(items)
    items.sort(key=lambda x: x["citekey"])

    out = args.out
    (out / "pdf").mkdir(parents=True, exist_ok=True)
    (out / "txt").mkdir(exist_ok=True)
    keep = set()
    has_pdftotext = shutil.which("pdftotext") is not None
    for it in items:
        it["files"] = []
        for n, src in enumerate(it["pdfs"]):
            dst = out / "pdf" / (it["citekey"] + (f"_{n + 1}" if n else "") + ".pdf")
            txt = out / "txt" / (dst.stem + ".txt")
            changed = sync_file(src, dst)
            if has_pdftotext and (changed or not txt.exists()):
                subprocess.run(["pdftotext", "-enc", "UTF-8", str(dst), str(txt)], check=False)
            it["files"].append(dst)
            keep |= {dst.name, txt.name}
    for d in ("pdf", "txt"):
        for p in (out / d).iterdir():
            if p.name not in keep:
                p.unlink()

    (out / "references.bib").write_text("\n".join(bibtex(it) for it in items), encoding="utf-8")
    header = (f"# Zotero collection '{args.collection}' ({args.library or 'My Library'})\n\n"
              f"Generated by ../export_zotero.py. Do not edit by hand.\n"
              f"{len(items)} entries. Paths are relative to this folder.\n\n")
    (out / "INDEX.md").write_text(header + "\n".join(index_entry(it, out) for it in items), encoding="utf-8")
    n_pdf = sum(len(it["files"]) for it in items)
    print(f"{len(items)} entries, {n_pdf} PDFs -> {out}")
    if not has_pdftotext:
        print("pdftotext not found: txt/ not generated (install poppler-utils)")


if __name__ == "__main__":
    main()
