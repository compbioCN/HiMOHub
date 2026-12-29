"""Bounded follow-ups about coverage, probes and matches. Never infer new biological entities."""

import re
from research68 import blocked
import subset307 as sub

PROBES = re.compile(r"""(?ix)
  (?:how\s+many|which|what)\s+(?:source\s+|mapped\s+|individual\s+|array\s+)?(?:probes?|probe\s+sets?|features?|rows?|probe\s+ids?)
  (?:\s+(?:map|mapped|are\s+mapped|correspond|match|were\s+used|are\s+there|were\s+there|are\s+used|are))?
  (?:\s+(?:to|for|in)\s+(?:this|the|that)\s+(?:gene|study|matrix|dataset))?
 |(?:can\s+i\s+see|show(?:\s+me)?|check|open|see|list)\s+(?:the\s+)?(?:individual\s+|raw\s+|original\s+|source\s+|all\s+)?(?:probes?|probe\s+ids?|source\s+rows?|probe(?:[- ]level)?\s+values|matrix\s+rows|expression\s+values)(?:\s+for\s+this\s+gene)?
 |(?:are\s+there\s+(?:multiple|several)|is\s+there\s+more\s+than\s+one)\s+(?:probes?|rows?)\s+for\s+this\s+gene
 |how\s+(?:are|were|did\s+you)\s+(?:the\s+)?(?:multiple\s+|individual\s+)?probes?\s+(?:merged|combined|summarized|aggregated|collapsed|mapped)
 |(?:are|were)\s+(?:the\s+)?(?:individual\s+|raw\s+)?probe(?:[- ]level)?\s+values\s+constant
 |(?:do|did)\s+(?:the\s+)?(?:individual\s+|raw\s+)?probes?\s+(?:vary|change)
 |why\s+(?:is\s+there\s+no\s+(?:test|P[- ]value)|(?:wasn['’]t|was|is)\s+(?:this\s+gene|it)\s+(?:not\s+)?(?:tested|untestable)|can['’]t\s+it\s+be\s+tested)
 |(?:这个基因|同一(?:个)?基因|该基因)?(?:对应|匹配|映射到|用到|用了|有|包含|对应了|对应的是)?(?:多少|几|哪些|多个|多)(?:个|条|行)?(?:探针|探针组|原始行|特征|行)(?:对应这个基因|吗|呢)?
 |(?:这个基因|该基因)?(?:有|对应)(?:多个|多条)(?:探针|行)吗
 |(?:看看|查看|打开|显示|给我看|看|列出|直接看)?(?:一下)?(?:每条|每个|各个|各条|所有|原始|单个|单条|逐个)?(?:探针|探针编号|探针名|探针ID|原始行|矩阵原始行)(?:的)?(?:表达值|表达量|取值|数据|数值|原始值|有变化吗|有变异吗|都一样吗|也不变吗|是否有变化|分别是什么|是什么|有哪些|呢)?
 |(?:这|多|同一基因的多|这几|这几条|多个|多条)?(?:个|条)?(?:探针|原始行)(?:是)?(?:如何|怎么|怎样)(?:合并|汇总|取值|处理|计算|聚合)(?:的)?
 |(?:是不是|是)?(?:因为|在)?(?:合并供者|供者聚合|供者合并|按供者合并|合并探针|取中位数)(?:后|之后)?(?:才|导致)?(?:无法检验|不能检验|没有变化|没有变异|没法检验)(?:吗)?
 |(?:为什么|为何)(?:这个基因|它)?(?:无法检验|没有检验值|没有P值|不能检验|没有检验结果)
""")
PROJECT = re.compile(r"(?i)(?:(?:show )?only|只看|只保留|仅看|限于)\s*(?:GSE\d{3,10})")


def request(q):
    return (
        isinstance(q, str)
        and len(q) <= 124
        and not blocked(q)
        and not sub.BLOCK(q)
        and not sub.RESET(q)
        and bool(PROBES.fullmatch(q.strip(" \t\n.,?!。？，！")))
    )
