import unittest

from amber2gaussian import replace_nonamber_names


class ReplaceNonamberNamesTest(unittest.TestCase):
    def test_renamed_type_does_not_clash_with_existing_type(self):
        # "cd" used to be renamed to "CI", clashing with the existing
        # "CI" type (issue #16)
        conversion = replace_nonamber_names({"c", "c3", "ca", "cc", "cd", "CI"})
        self.assertEqual(conversion["CI"], "CI")
        self.assertNotEqual(conversion["cd"], "CI")
        self.assertEqual(len(set(conversion.values())), len(conversion))

    def test_more_types_than_suffixes(self):
        # More than 18 lowercase types used to raise IndexError (issue #16)
        types = {f"x{index}" for index in range(19)}
        conversion = replace_nonamber_names(types)
        self.assertEqual(len(set(conversion.values())), len(types))

    def test_ion_names_are_not_reused(self):
        # Enough "q" types that the made-up names would reach "QN"/"QC"
        types = {"Na+", "Cl-"} | {f"q{index}" for index in range(30)}
        conversion = replace_nonamber_names(types)
        self.assertEqual(conversion["Na+"], "QN")
        self.assertEqual(conversion["Cl-"], "QC")
        self.assertEqual(len(set(conversion.values())), len(types))

    def test_too_many_types_with_same_initial_is_a_clean_error(self):
        types = {f"x{index}" for index in range(37)}
        with self.assertRaises(SystemExit):
            replace_nonamber_names(types)

    def test_existing_conversions_do_not_change(self):
        self.assertEqual(
            replace_nonamber_names({"CA", "c", "n", "Na+", "Cl-"}),
            {"CA": "CA", "c": "CE", "n": "NF", "Na+": "QN", "Cl-": "QC"})


if __name__ == "__main__":
    unittest.main()
