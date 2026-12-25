"""Strict batch FASTA validation, preserving user identifiers outside BLAST."""
from dataclasses import asdict, dataclass
import hashlib
import re

from fishbarcode.data import IUPAC_DNA

MAX_BYTES = 256_000
MAX_QUERIES = 100


@dataclass(frozen=True)
class Query:
    key: str
    identifier: str
    description: str
    sequence: str
    source_label: str | None

    def metadata(self):
        return {**{k: v for k, v in asdict(self).items() if k != "sequence"}, "length": len(self.sequence),
                "ambiguity_fraction": sum(base not in "ACGT" for base in self.sequence) / len(self.sequence)}


def parse_batch(text: str) -> list[Query]:
    if len(text.encode("utf-8")) > MAX_BYTES:
        raise ValueError("FASTA文件超过256 KB。")
    text = text.lstrip("\ufeff").strip()
    if not text or not text.startswith(">"):
        raise ValueError("请输入以 > 标识行开头的FASTA序列。")
    records, header, parts = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(parts)))
            header, parts = line[1:].strip(), []
        else:
            parts.append("".join(line.split()).upper())
    if header is not None:
        records.append((header, "".join(parts)))
    if not records or len(records) > MAX_QUERIES:
        raise ValueError("每个任务支持1至100条序列。")
    seen, result = set(), []
    for i, (header, sequence) in enumerate(records):
        if not header:
            raise ValueError("FASTA标识行不能为空。")
        identifier = header.split()[0]
        if len(header) > 1000 or len(identifier) > 120 or any(ord(c) < 32 for c in header):
            raise ValueError("序列标识过长或包含控制字符。")
        if identifier in seen:
            raise ValueError(f"序列标识重复：{identifier}")
        seen.add(identifier)
        if not 50 <= len(sequence) <= 1000:
            raise ValueError(f"{identifier}：长度需为50至1000 bp。")
        invalid = set(sequence) - IUPAC_DNA
        if invalid:
            raise ValueError(f"{identifier}：存在非IUPAC DNA字符（{''.join(sorted(invalid))[:12]}）；请去除数字、缺口或其他字符。")
        if sum(base not in "ACGT" for base in sequence) / len(sequence) > .05:
            raise ValueError(f"{identifier}：模糊碱基超过5%。")
        match = re.search(r"(?:^|\s)species=([A-Za-z][A-Za-z-]+_[a-z][a-z-]+)(?:\s|$)", header)
        label = match.group(1).replace("_", " ") if match else None
        result.append(Query(f"q{i+1:06d}", identifier, header, sequence, label))
    return result


def normalized_fasta(queries):
    return "".join(f">{q.key}\n{q.sequence}\n" for q in queries)


def sha_bytes(data: bytes):
    return hashlib.sha256(data).hexdigest()
