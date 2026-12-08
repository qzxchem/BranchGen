"""BranchGen: SMILES -> TS1, TS2 and 7R structures of Cr(P,N) ethylene oligomerization catalysts."""
from .core import Reference, build
from .generate import generate, TEMPLATES, REF_SMILES

__version__ = "1.0.0"
__all__ = ["Reference", "build", "generate", "TEMPLATES", "REF_SMILES"]
