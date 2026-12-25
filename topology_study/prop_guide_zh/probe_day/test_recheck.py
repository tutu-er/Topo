"""Bookmark drift tests on in-memory source copies only."""

from unittest import TestCase, main

from build import scenario, sources
from recheck import HOMES, PROBE, suggest


class RecheckTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.original = sources()
        cls.anchors = scenario(cls.original)[1]["items"]

    def setUp(self):
        self.copy = {p: ["# inserted"] * 8 + rows for p, rows in self.original.items()}

    def rows(self):
        return {(r["filePath"], r["line"]): r for r in suggest(self.original, self.copy, self.anchors)}

    def change_call(self, replacement):
        self.copy[PROBE][478] = self.copy[PROBE][478].replace("world.deliver(h, u)", replacement)

    def test_shift_including_same_named_methods(self):
        rows = self.rows()
        self.assertEqual(len(rows), 27)
        for (_, line), row in rows.items():
            self.assertEqual((row["status"], row["suggestedLine"]), ("文本匹配", line + 8))
        self.assertEqual(rows[HOMES, 446]["scope"], "Microgrids.deliver")

    def test_keyword_rewrite_is_only_a_candidate(self):
        self.change_call("world.deliver(h, u=u)")
        row = self.rows()[PROBE, 471]
        self.assertEqual((row["status"], row["suggestedLine"]), ("参数等价候选", 479))

    def test_formatting_only(self):
        self.change_call("world.deliver( h,u )")
        self.assertEqual(self.rows()[PROBE, 471]["status"], "语法匹配")

    def test_wrong_binding(self):
        for call in (
            "world.deliver(h, u=h)",
            "world.deliver(u, h)",
            "world.deliver(h, v=u)",
            "other.deliver(h, u=u)",
            "world.deliver(h+1, u=u)",
            "world.deliver(h, u=u, flag=True)",
        ):
            with self.subTest(call=call):
                self.copy[PROBE][478] = self.original[PROBE][470]
                self.change_call(call)
                self.assertIsNone(self.rows()[PROBE, 471]["suggestedLine"])

    def test_wrong_signature(self):
        self.change_call("world.deliver(h, u=u)")
        for params in ("self, u, h", "self, h, v", "self, h, u, /", "self, h, *, u"):
            with self.subTest(params=params):
                self.copy[HOMES][453] = f"    def deliver({params}):"
                self.assertIsNone(self.rows()[PROBE, 471]["suggestedLine"])

    def test_duplicate_class_and_method(self):
        self.copy[HOMES].extend(["class Microgrids:", "    def deliver(self, h, u): pass"])
        rows = self.rows()
        self.assertIsNone(rows[HOMES, 446]["suggestedLine"])
        self.assertIsNone(rows[PROBE, 471]["suggestedLine"])

    def test_two_possible_calls(self):
        self.copy[PROBE].insert(478, self.copy[PROBE][478])
        self.change_call("world.deliver(h, u=u)")
        self.assertIsNone(self.rows()[PROBE, 471]["suggestedLine"])

    def test_missing_definition(self):
        self.copy[HOMES][453] = "    def renamed(self, h, u):"
        self.assertIsNone(self.rows()[HOMES, 446]["suggestedLine"])

    def test_unreadable_or_missing_module(self):
        self.copy[HOMES].append("def broken(")
        del self.copy["alg2.py"]
        rows = self.rows()
        for key in [(HOMES, 446), (PROBE, 471), ("alg2.py", 168)]:
            self.assertEqual(rows[key]["status"], "需人工检查")


if __name__ == "__main__":
    main()
