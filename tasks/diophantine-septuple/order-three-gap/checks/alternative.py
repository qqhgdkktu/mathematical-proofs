"""Recompute the local sets by direct substitution rather than Taylor bounds."""
import extend
from alternate import code,local
if __name__=="__main__":
    extend.symbol=code
    extend.local_classes=local
    extend.main()
