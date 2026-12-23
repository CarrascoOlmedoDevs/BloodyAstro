"""Compatibility imports for scripts written before the BloodyAstro rename."""
if __package__:
    from .bloodyastro import IndexedEngine, Measurement, PreparedCurve
else:
    from bloodyastro import IndexedEngine, Measurement, PreparedCurve
