import unittest
from evidence import evidence_level


class EvidenceLevels(unittest.TestCase):
    def test_levels_and_conflict_precedence(self):
        supported = dict(family_supported=True, partial_or_conflicting=False)
        function = dict(reaction_discriminated=True, exact_function_anchors=True, differential_assays=True)
        self.assertEqual(evidence_level(**supported, **function, strict_independent_benchmark=True), 'E1')
        self.assertEqual(evidence_level(**supported, **function), 'E2')
        self.assertEqual(evidence_level(**supported, reaction_discriminated=True), 'E3')
        self.assertEqual(evidence_level(family_supported=True, partial_or_conflicting=True, **function), 'E4')
        self.assertEqual(evidence_level(family_supported=False, partial_or_conflicting=False), 'E5')


if __name__ == '__main__':
    unittest.main()
