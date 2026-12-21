import os
import sys
import unittest
import runpy
import tkinter as tk
from tkinter import ttk
from unittest.mock import patch


@unittest.skipUnless(os.getenv("DISPLAY") or sys.platform in ("darwin","win32"), "needs a display")
class NavigationTests(unittest.TestCase):
    def test_round_trip(self):
        with patch.object(tk.Tk, "mainloop"), patch("tkinter.messagebox.showerror"):
            app = runpy.run_module("pynnotate.pynnotate_graphic", run_name="__main__")
        root = app["root"]
        self.addCleanup(root.destroy)
        errors = []
        root.report_callback_exception = lambda *args: errors.append(args)
        frames = app["frames"]

        def buttons(parent):
            for child in parent.winfo_children():
                if isinstance(child, ttk.Button):
                    yield child
                yield from buttons(child)

        widths = []
        for size in ("900x740", "580x440", "1024x800"):
            root.geometry(size)
            root.update()
            for step, i in enumerate([*range(6), *range(4,-1,-1)]):
                frame, content = frames[i]
                self.assertTrue(frame.winfo_ismapped(), i)
                self.assertTrue(content.winfo_ismapped(), i)
                self.assertEqual([j for j, (_, c) in enumerate(frames) if c.winfo_ismapped()], [i])
                if i == 2:
                    self.assertEqual(len({w.winfo_rooty() for w in app["frame_checkboxes"].winfo_children()}), 1)
                self.assertLess(content.winfo_width(), 1300)
                self.assertLess(content.winfo_rootx(),root.winfo_rootx()+root.winfo_width())
                self.assertIsNotNone(root.winfo_containing(frame.winfo_rootx()+20,frame.winfo_rooty()+20))
                if i in (2,5):
                    fields = ("ids","genes","org","title","add") if i == 2 else ("email","path","folder_name")
                    edges = []
                    for key in fields:
                        field = app["entry_"+key]
                        block = field.master
                        title = block.grid_slaves(row=0)[0]
                        end = next(buttons(block), field)
                        left = field.winfo_rootx()
                        right = end.winfo_rootx()+end.winfo_width()
                        edges.append((left, right))
                        self.assertLessEqual(abs(left+right-2*title.winfo_rootx()-title.winfo_width()), 1)
                        self.assertLessEqual(abs(left+right-2*content.winfo_rootx()-content.winfo_width()), 1)
                    self.assertEqual(len(set(edges)), 1)
                    widths.append([b-a for a,b in edges])
                    entry = app["entry_"+fields[1]]
                    action = next(buttons(entry.master))
                    self.assertEqual(action.winfo_rooty(), entry.winfo_rooty())
                    self.assertGreater(action.winfo_rootx(), entry.winfo_rootx()+entry.winfo_width())
                    if step > 5:
                        self.assertEqual(entry.get(),"sample")
                    if not entry.get():
                        entry.insert(0,"sample")
                    self.assertEqual(entry.get(),"sample")
                if step == 10:
                    break
                label = "Start" if i==0 else ("Next" if step < 5 else "Previous")
                btn = next(b for b in buttons(content) if label in str(b.cget("text")))
                btn.invoke()
                root.update()
                self.assertFalse(errors, errors)
        self.assertEqual(len({w for row in widths for w in row}),1,widths)
