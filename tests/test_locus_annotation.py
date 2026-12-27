"""Focused checks for annotation geometry, ambiguity and exported evidence."""
from collections import namedtuple
import csv
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import pandas as pd

from kovar_research.locus_annotation import create_geometry, qualify_reference, resolve_hits, annotate_work
from kovar_research.network import build_gene_network
from kovar_research.annotation_inputs import annotation_environment, main as annotation_main
from kovar_research.pyseer_draft import filter_draft_hits


class AnnotationEnvironmentTests(unittest.TestCase):
    def test_selected_python_environment_supplies_native_tools_and_isolated_imports(self):
        executable = str(Path(tempfile.gettempdir())/'annotation-env/bin/python')
        def locate(name,path=None):
            if name==executable: return executable
            self.assertTrue(path.startswith(str(Path(executable).parent)+os.pathsep))
            return str(Path(executable).parent/name)
        probe = subprocess.CompletedProcess([],0,stdout=json.dumps(dict(pyseer='fixture',pybedtools='fixture')),stderr='')
        with patch.dict(os.environ,{'PYTHONPATH':'must-not-leak'}), \
             patch('kovar_research.annotation_inputs.shutil.which',side_effect=locate), \
             patch('kovar_research.annotation_inputs.subprocess.run',return_value=probe) as run:
            environment, report = annotation_environment(executable)
        self.assertNotIn('PYTHONPATH',environment)
        self.assertEqual(run.call_args.kwargs['env'],environment)
        self.assertEqual(report['python'],executable)
        self.assertIn('gff2bed',report['executables'])

    def test_reports_all_missing_dependencies_before_preparing_references(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            selected,fasta,unitigs,panaroo = [root/name for name in ('pairs.tsv','samples.fa','unitigs','genes.csv')]
            selected.write_text('u\tv\n0\t1\n')
            for path in (fasta,unitigs,panaroo): path.write_text('placeholder')
            bakta = root/'bakta'
            bakta.mkdir()
            executable = str(Path(tempfile.gettempdir())/'annotation-env/bin/python')
            def locate(name,path=None): return executable if str(name)==executable else None
            probe = subprocess.CompletedProcess([],1,stdout='',stderr='No module named pyseer')
            argv = ['--selected',str(selected),'--fasta',str(fasta),'--unitigs',str(unitigs),
                    '--panaroo',str(panaroo),'--bakta',str(bakta),'--out',str(root/'output'),
                    '--pyseer-python',executable]
            with patch('kovar_research.annotation_inputs.shutil.which',side_effect=locate), \
                 patch('kovar_research.annotation_inputs.subprocess.run',return_value=probe), \
                 patch('kovar_research.annotation_inputs.prepare_inputs',side_effect=AssertionError('late dependency check')):
                self.assertEqual(annotation_main(argv),2)
                with self.assertRaises(ValueError) as error:
                    annotation_environment(executable)
            for name in ('bwa','bedtools','gff2bed','pyseer'):
                self.assertIn(name,str(error.exception))


class DraftHitFilterTests(unittest.TestCase):
    def test_cross_contig_hit_is_discarded_and_the_unitig_can_map_later(self):
        mapping = namedtuple('Mapping', ['mapped', 'positions'])
        hits = {
            'first': [mapping(True, [('kvref66_ctg23', 1442, 1502, '+')]),
                      mapping(True, [('kvref66_ctg23', 1442, 1502, '-'),
                                     ('kvref66_ctg24', 140, 200, '+')]),
                      mapping(True, [])],
            'second': [mapping(True, [('kvref67_ctg0', 1, 61, '-')])],
        }
        contigs = {'kvref66_ctg23': ('sample66', 'contig23', 1500),
                   'kvref66_ctg24': ('sample66', 'contig24', 200),
                   'kvref67_ctg0': ('sample67', 'contig0', 500)}
        audit = io.StringIO()
        mapper = filter_draft_hits(lambda ref, fasta, algorithm: iter(hits[ref]), contigs,
                                   [74, 91, 92], csv.writer(audit, delimiter='\t'))
        first = list(mapper('first', 'queries.fa', 'fastmap'))
        self.assertEqual(first[0], mapping(False, []))
        self.assertEqual(first[1], mapping(True, [('kvref66_ctg24', 140, 200, '+')]))
        self.assertEqual(first[2], mapping(True, []))
        self.assertEqual(list(mapper('second', 'remaining.fa', 'fastmap')), hits['second'])
        self.assertEqual([line.split('\t') for line in audit.getvalue().splitlines()],
                         [['74', 'sample66', 'contig23', 'kvref66_ctg23', '1442', '1502', '1500'],
                          ['91', 'sample66', 'contig23', 'kvref66_ctg23', '1442', '1502', '1500']])

    def test_unknown_contig_is_an_input_error(self):
        mapping = namedtuple('Mapping', ['mapped', 'positions'])
        mapper = filter_draft_hits(lambda *args: iter([mapping(True, [('unknown', 1, 61, '+')])]),
                                   {}, [74], csv.writer(io.StringIO(), delimiter='\t'))
        with self.assertRaisesRegex(ValueError, 'Unknown qualified contig'):
            list(mapper('reference', 'queries.fa', 'fastmap'))


class LocusAnnotationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.db = create_geometry(self.work / "gene_geometry.sqlite")
        self.addCleanup(self.db.close)
        self.db.execute("INSERT INTO contigs VALUES ('ref0', 'sample0', 'contig_1', 5000)")
        self.db.executemany("INSERT INTO cds VALUES (?, ?, ?, ?, ?, ?)", [
            ('ref0', 1000, 1200, '+', 'gyr_cluster', 'gyrA'),
            ('ref0', 3000, 3200, '-', 'tet_cluster', 'tetK')])
        self.metadata = {'gyr_cluster': {'label': 'gyrA'}, 'tet_cluster': {'label': 'tetK'}}

    def resolve(self, start, end, window=500):
        return resolve_hits(f"ref0:{start}-{end};;;", self.db, self.metadata, window)

    def test_overlap_boundaries_and_strand(self):
        status, rows, gene = self.resolve(999, 1000)
        self.assertEqual((status, gene, rows[0]['annotation_class'], rows[0]['distance_bp']),
                         ('RESOLVED', 'gyr_cluster', 'coding', 0))
        self.assertEqual(self.resolve(400, 500)[1][0]['distance_bp'], 500)
        self.assertEqual(self.resolve(400, 499)[0], 'INTERGENIC_OUTSIDE_WINDOW')
        self.assertEqual(self.resolve(400, 500, 0)[0], 'INTERGENIC_OUTSIDE_WINDOW')
        self.assertEqual(self.resolve(1201, 1210)[1][0]['annotation_class'], 'downstream')
        self.assertEqual(self.resolve(2900, 2950)[1][0]['annotation_class'], 'downstream')
        self.assertEqual(self.resolve(3201, 3250)[1][0]['annotation_class'], 'upstream')

    def test_ambiguity_and_unresolved_cds(self):
        self.db.execute("INSERT INTO cds VALUES ('ref0', 1400, 1500, '+', 'tet_cluster', 'copy')")
        self.assertEqual(self.resolve(1250, 1260)[0], 'AMBIGUOUS')
        self.db.execute("INSERT INTO cds VALUES ('ref0', 999, 1002, '+', '__UNRESOLVED_CDS', 'unresolved')")
        self.assertEqual(self.resolve(999, 1000)[0], 'AMBIGUOUS')
        raw = 'ref0:1100-1150;;;,ref0:3100-3150;;;'
        self.assertEqual(resolve_hits(raw, self.db, self.metadata, 500)[0], 'AMBIGUOUS')

    def test_qualified_references_and_aliases(self):
        fasta, gff = self.work/'raw.fna', self.work/'raw.gff'
        fasta.write_text('>contig_1\n' + 'A'*100 + '\n')
        gff.write_text('contig_1\tBakta\tCDS\t10\t20\t.\t-\t0\tID=cds1;gene=gyrA\n')
        metadata = {'cluster': {'label': 'cluster'}}
        for index in (1, 2):
            fa, mapped, count = qualify_reference(fasta, gff, self.work/str(index), f'sample{index}', index,
                                                 {'cds1': {'cluster'}}, metadata, self.db)
            self.assertEqual(count, 1)
            self.assertTrue(fa.read_text().startswith(f'>kvref{index}_ctg0\n'))
            self.assertTrue(mapped.read_text().splitlines()[1].startswith(f'kvref{index}_ctg0\t'))
        self.assertEqual(metadata['cluster']['label'], 'gyrA')

    def test_audit_mapping_and_network_evidence(self):
        self.db.commit()
        (self.work/'selected_loci.json').write_text(json.dumps([0, 1, 2]))
        (self.work/'gene_metadata.json').write_text(json.dumps(self.metadata))
        (self.work/'annotation_preparation.json').write_text('{}')
        (self.work/'pyseer_hits.tsv').write_text('AAA\t0\tref0:950-999;;;\nAAA\t1\tref0:3100-3150;;;\n')
        output = self.work/'mapping.tsv'
        summary = annotate_work(self.work, output)
        self.assertEqual(summary['annotation_status_counts'], {'RESOLVED': 2, 'UNMAPPED': 1})
        with output.open() as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual(rows[0]['annotation_class'], 'upstream')
        self.assertEqual(rows[0]['annotation_distance_max_bp'], '1')
        signals = pd.DataFrame([dict(u=0, v=1, p_primary=1e-9, adjusted_beta=1.,
                                     adjusted_odds_ratio=2.718, effect_status='OK')])
        nodes, edges = build_gene_network(signals, pd.read_csv(output, sep='\t'))
        self.assertEqual(edges.iloc[0].n_nearby_locus_pairs, 1)
        self.assertEqual(edges.iloc[0].representative_u_annotation_class, 'upstream')
        self.assertEqual(nodes.set_index('gene').loc['gyr_cluster', 'n_nearby_loci'], 1)
        self.assertEqual(nodes.set_index('gene').loc['tet_cluster', 'n_coding_loci'], 1)


if __name__ == '__main__':
    unittest.main()
