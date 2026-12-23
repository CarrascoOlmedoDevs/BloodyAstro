"""Compatibility imports for scripts written before the BloodyAstro rename."""
if __package__:
    from .bloodyastro import Engine, Measurement
else:
    from bloodyastro import Engine, Measurement
