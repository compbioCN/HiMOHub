"""In-memory checks against the reference set. No candidate outputs are read."""
import copy
import unittest
import check_gold as cg

class CheckGrades(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.questions,cls.keys=cg.verify()
        cls.tid=next(k for k,r in cls.keys.items() if len(r["plan"])>1)
        cls.predicted={k:{"plan":r["plan"][::-1],"results":r["expected"][::-1]} for k,r in cls.keys.items()}

    def total(self,preds,planonly=False):
        return sum(row['correct'] for row in cg.evaluate(self.questions,self.keys,preds,planonly))

    def test_order(self):
        self.assertEqual(self.total(self.predicted),120)
        p=copy.deepcopy(self.predicted)
        p[self.tid]["results"].reverse()
        self.assertEqual(self.total(p),119)
        self.assertEqual(self.total(p,True),120)

    def test_missing_unknown(self):
        p=copy.deepcopy(self.predicted)
        row=p.pop(self.tid)
        self.assertEqual(self.total(p),119)
        p['UNKNOWN']=row
        with self.assertRaises(ValueError):self.total(p)

    def test_duplicate_or_extra_arg(self):
        p=copy.deepcopy(self.predicted)
        steps=p[self.tid]["plan"]
        steps.append(steps[0])
        self.assertEqual(self.total(p,True),119)
        steps.pop()
        steps[0]['extra']=True
        self.assertEqual(self.total(p),119)

    def test_fields(self):
        self.assertFalse(cg.agrees({'a':1},{'a':True}))
        self.assertFalse(cg.agrees({'a':1},{'a':1.0}))
        self.assertFalse(cg.agrees({'a':1.0},{'a':float('nan')}))
        self.assertFalse(cg.agrees({'a':0.12},{'a':0.121}))
        self.assertTrue(cg.agrees({'a':0.12},{'a':0.120000001,'b':0}))
        self.assertFalse(cg.agrees({'a':0.12,'b':0},{'a':0.12}))

    def test_missing_result(self):
        p=copy.deepcopy(self.predicted)
        p[self.tid]['results'][0]={}
        self.assertEqual(self.total(p),119)
        self.assertEqual(self.total(p,True),120)

if __name__=='__main__':
    unittest.main()
