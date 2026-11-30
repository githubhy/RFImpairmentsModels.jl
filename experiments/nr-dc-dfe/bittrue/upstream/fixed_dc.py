"""Integer-exact scalar tracking reference (one ADC branch, replicate for I/Q).
No full DFE RTL claim. Estimate is expressed in ADC codes with F fractional bits.
A gated, causal, one-sample-old estimate is subtracted before the update.
"""
from dataclasses import dataclass

def round_shift_even(x: int, s: int) -> int:
    if s < 0: raise ValueError('shift must be nonnegative')
    if s == 0: return x
    q,r=divmod(x,1<<s); half=1<<(s-1)
    return q+int(r>half or (r==half and q&1))

def sat(x: int, bits: int) -> int:
    return max(-(1<<(bits-1)), min((1<<(bits-1))-1,x))

@dataclass
class Tracker:
    bits: int=12
    frac: int=16
    shift: int=12
    state: int=0
    def __post_init__(self):
        if self.bits<2 or self.shift<1 or self.frac<self.shift+1:
            raise ValueError('require B>=2, K>=1 and F>=K+1')
        if self.state != sat(self.state,self.bits+self.frac):
            raise ValueError('state out of range')
    def tick(self, sample: int, enable: bool=True):
        if sample != sat(sample,self.bits): raise ValueError('ADC code out of range')
        target=sample<<self.frac
        error=target-self.state # B+F+1 signed bits, no overflow
        # Return widened fractional result: exact pre-update residual, B+F+1 bits.
        if enable:
            self.state=sat(self.state+round_shift_even(error,self.shift),self.bits+self.frac)
        return error
