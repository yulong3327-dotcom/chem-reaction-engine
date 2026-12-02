"""中国高中无机化学反应预测规则引擎（纯确定性，运行时不依赖 LLM）。"""
from .aqueous_models import AqueousMixture, AqueousResult
from .engine import ReactionEngine
from .knowledge import KnowledgeBase
from .models import Condition, Equation, Ion, ReactionBranch, ReactionResult, Substance
from .parser import FormulaParser, parse_formula
from .version import __version__

__all__ = [
    "ReactionEngine", "KnowledgeBase", "FormulaParser", "parse_formula",
    "Condition", "Equation", "Ion", "ReactionBranch", "ReactionResult", "Substance",
    "AqueousMixture", "AqueousResult", "__version__",
]
