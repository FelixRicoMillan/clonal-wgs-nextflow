#!/usr/bin/env python3
"""Optional GATK 2.6.5 UnifiedGenotyper ONT validation; never replaces BCFtools.

Requires a compatible legacy Java runtime, samtools and bcftools. GATK3 and
GATK4 HaplotypeCaller are not interchangeable. The quality threshold below
is an explicit pipeline choice, not a published Greig parameter.
"""
import argparse
import gzip
import os
import subprocess
import tempfile
from pathlib import Path


def run(args):
    print('+', ' '.join(map(str, args)), flush=True)
    subprocess.run(list(map(str, args)), check=True)


def find_java(explicit=None):
    """Java para GATK 2.6.5 (necesita un Java antiguo; con Java moderno falla).

    Orden: --java, variable GATK_JAVA, entorno conda 'gatk2_java7', Java 8 del
    sistema y, como último recurso, 'java' del PATH.
    """
    if explicit:
        return str(explicit)
    if os.environ.get('GATK_JAVA'):
        return os.environ['GATK_JAVA']
    roots = []
    prefix = os.environ.get('CONDA_PREFIX')
    if prefix:
        roots.append(Path(prefix).parent)  # carpeta "envs" que contiene el entorno activo
    roots.append(Path.home() / 'miniforge3' / 'envs')
    candidates = [r / 'gatk2_java7' / 'bin' / 'java' for r in roots]
    candidates.append(Path('/usr/lib/jvm/java-8-openjdk-amd64/jre/bin/java'))
    for c in candidates:
        if c.is_file() and os.access(c, os.X_OK):
            return str(c)
    return 'java'


def main():
    p = argparse.ArgumentParser()
    p.add_argument('action', choices=['call'])
    p.add_argument('--jar', required=True, type=Path)
    p.add_argument('--reference', required=True, type=Path)
    p.add_argument('--bam', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--java', default=None, help='Java legacy para GATK (por defecto: auto)')
    a = p.parse_args()
    a.output.parent.mkdir(parents=True, exist_ok=True)
    java = find_java(a.java)
    print(f'Java para GATK: {java}', flush=True)
    run([java, '-version'])
    fai = Path(str(a.reference) + '.fai')
    if not fai.is_file():
        run(['samtools', 'faidx', a.reference])
    dictionary = a.reference.with_suffix('.dict')
    if not dictionary.is_file():
        with dictionary.open('w') as dest, fai.open() as src:
            dest.write('@HD\tVN:1.5\tSO:unsorted\n')
            for line in src:
                name, length = line.rstrip('\n').split('\t')[:2]
                dest.write(f'@SQ\tSN:{name}\tLN:{length}\n')
    with tempfile.TemporaryDirectory(prefix='gatk_ug_', dir=a.output.parent) as tmp:
        tmp = Path(tmp)
        rg_bam = tmp / 'with_rg.bam'
        run(['samtools', 'addreplacerg', '-r', 'ID:ONT', '-r', 'SM:ONT', '-r', 'PL:ONT',
             '-m', 'overwrite_all', '-o', rg_bam, a.bam])
        run(['samtools', 'index', rg_bam])
        raw = tmp / 'variants.vcf'
        ug = [java, '-jar', a.jar, '-T', 'UnifiedGenotyper', '-R', a.reference,
              '-I', rg_bam, '-glm', 'SNP', '-allowPotentiallyMisencodedQuals', '-ploidy', '1', '-stand_call_conf', '30.0',
              '-o', raw]
        run(ug)
        run(['bcftools', 'view', '-Oz', '-o', a.output, raw])
        run(['bcftools', 'index', '-t', a.output])


if __name__ == '__main__':
    main()
