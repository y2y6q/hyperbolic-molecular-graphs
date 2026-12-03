# -*- coding: utf-8 -*-
"""List every string that reaches a slide, so the Chinese dictionary can be
written against a complete list.  python collect_strings.py > strings.txt"""
import io
import json
import sys

import deckkit as K

K.COLLECT = K.OrderedCollector()
src = io.open("build_deck.py", encoding="utf-8").read()
g = {"__name__": "__main__", "__file__": "build_deck.py"}
exec(compile(src, "build_deck.py", "exec"), g)

items = list(K.COLLECT)
json.dump(items, io.open("strings.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
sys.stderr.write("%d strings -> strings.json\n" % len(items))
