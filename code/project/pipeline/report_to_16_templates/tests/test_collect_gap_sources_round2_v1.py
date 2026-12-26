from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wgs_phase1_pipeline'))
from collect_gap_sources_round2_v1 import aliases_for,score_index,indexed_matches,TableParser,expand_rows,PROXY_OR_DIRECTION


def metadata(identity,label,mapped):
    return {'Polygenic Score (PGS) ID':identity,'Reported Trait':label,'Mapped Trait(s) (EFO label)':mapped,
        'Number of Variants':'2','Type of Variant Weight':'beta','Publication (doi)':'test',
        'Release Date':'2026-01-01','License/Terms of Use':'test','Ancestry Distribution (%) - PGS Evaluation':'East Asian:100'}


class SecondRoundSourceTests(unittest.TestCase):
    def test_lab_numeric_id_is_not_turned_into_search_alias(self):
        item={'template_name':'体检分析助手','name_cn':'血清甘油三酯','trait_id':None,'index_id':1}
        self.assertIn('Triglycerides',aliases_for(item));self.assertNotIn('1',aliases_for(item))

    def test_unknown_food_does_not_become_disease_or_proxy(self):
        item={'template_name':'饮食偏好','name_cn':'鸡蛋偏好','trait_id':'egg','index_id':None}
        self.assertEqual(aliases_for(item),['egg'])
        self.assertEqual(indexed_matches(['egg'],score_index([metadata('X','Egg allergy','food allergy')])),[])

    def test_mapped_lab_label_is_candidate_not_exact_reported_endpoint(self):
        index=score_index([metadata('X','INFLA-Score','C-reactive protein measurement|platelet count')])
        records=indexed_matches(['platelet count'],index)
        self.assertEqual(len(records),1);self.assertFalse(records[0]['reported_label_exact_match'])
        self.assertFalse(records[0]['rule_registered']);self.assertFalse(records[0]['coordinate_verified'])

    def test_aliases_do_not_duplicate_model_identity(self):
        index=score_index([metadata('X','Height','body height')])
        records=indexed_matches(['Height','body height','height'],index)
        self.assertEqual(len(records),1);self.assertTrue(records[0]['reported_label_exact_match'])

    def test_opposite_trait_directions_are_flagged(self):
        for key in ('night_person','loneliness_resistance','neuroticism'):
            self.assertIn(key,PROXY_OR_DIRECTION)

    def test_FDA_rowspan_retains_drug_with_its_gene_and_link(self):
        parser=TableParser();parser.feed('<h2>Section 1: Management</h2><table><tr><th>Drug</th><th>Gene</th><th>Subgroup</th><th>Info</th></tr><tr><td rowspan="2"><a href="https://source">Warfarin</a></td><td>CYP2C9</td><td>A</td><td>X</td></tr><tr><td>VKORC1</td><td>B</td><td>Y</td></tr></table>')
        rows=expand_rows(parser.tables[0]['rows'])
        self.assertEqual(parser.tables[0]['section'],'Section 1: Management')
        self.assertEqual([r[0]['text'] for r in rows[1:]],['Warfarin','Warfarin'])
        self.assertEqual(rows[2][1]['text'],'VKORC1');self.assertEqual(rows[2][0]['links'],['https://source'])

    def test_incomplete_rowspan_is_rejected(self):
        parser=TableParser();parser.feed('<table><tr><td rowspan="2">Drug</td><td>Gene</td></tr></table>')
        with self.assertRaisesRegex(ValueError,'incomplete_source_rowspan'):expand_rows(parser.tables[0]['rows'])


if __name__=='__main__':unittest.main()
