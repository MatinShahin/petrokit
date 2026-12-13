"""Petroleum economics: discounted cash flow, well cash-flow model with working
and net revenue interests, payout, breakeven price and sensitivity
(Society of Petroleum Evaluation Engineers practice; Mian, *Project Economics
and Decision Analysis*).

Money in any currency; volumes in bbl and Mscf; time steps of one period
(monthly by default for the well model).
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

BOE_PER_MSCF = 1.0 / 6.0


def _arr(x, n=None):
    a = np.asarray(x, dtype=float)
    if n is not None and a.ndim == 0:
        a = np.full(n, float(a))
    return a


# ---------------------------------------------------------------- discounting
def discount_factors(n_periods: int, rate: float, periods_per_year: int = 1, mid_period: bool = False) -> list[float]:
    """Discount factors 1/(1+i)^t for periods 0..n-1.

    Args:
        n_periods: number of periods.
        rate: annual discount rate, fraction (0.10 = 10%).
        periods_per_year: 1 annual, 12 monthly.
        mid_period: discount each period at its middle (t + 0.5), the usual
            convention for production cash flows; period 0 is never shifted.
    """
    t = np.arange(n_periods, dtype=float)
    if mid_period:
        t = np.where(t > 0, t - 0.5, 0.0)
    return ((1.0 + rate) ** (-t / periods_per_year)).tolist()


def npv(cash_flows: list[float], rate: float, periods_per_year: int = 1, mid_period: bool = False) -> float:
    """Net present value; the first cash flow is at time 0 (undiscounted).

    Args:
        cash_flows: cash flow per period, first at t = 0.
        rate: annual discount rate, fraction.
        periods_per_year: 1 annual, 12 monthly.
        mid_period: mid-period discounting for periods after the first.
    """
    cf = _arr(cash_flows)
    return float(np.sum(cf * np.asarray(discount_factors(len(cf), rate, periods_per_year, mid_period))))


def irr(cash_flows: list[float], periods_per_year: int = 1) -> float | None:
    """Internal rate of return (annual, effective), the rate where NPV = 0.

    Args:
        cash_flows: cash flow per period, first at t = 0.
        periods_per_year: 1 annual, 12 monthly.

    Returns None when the cash flows do not change sign or no root exists
    between -99% and 1000% per year.
    """
    cf = _arr(cash_flows)
    if not (np.any(cf < 0) and np.any(cf > 0)):
        return None

    def f(r):
        return npv(cf, r, periods_per_year)

    lo, hi = -0.99, 10.0
    grid = np.concatenate([np.linspace(lo, 0.5, 60), np.linspace(0.5, hi, 60)[1:]])
    vals = [f(r) for r in grid]
    for a, b, fa, fb in zip(grid, grid[1:], vals, vals[1:]):
        if fa == 0:
            return float(a)
        if fa * fb < 0:
            return float(brentq(f, a, b, xtol=1e-10))
    return None


def payout_period(cash_flows: list[float]) -> float | None:
    """Payout (payback) time in periods, interpolated within the period where
    cumulative cash flow turns positive; None if it never pays out.

    Args:
        cash_flows: cash flow per period, first at t = 0.
    """
    cum = np.cumsum(_arr(cash_flows))
    if cum[0] >= 0:
        return 0.0
    idx = np.where(cum >= 0)[0]
    if not len(idx):
        return None
    i = int(idx[0])
    prev = cum[i - 1]
    step = cum[i] - prev
    return float(i - 1 + (-prev / step if step else 0.0))


def profitability_index(cash_flows: list[float], rate: float, periods_per_year: int = 1) -> float:
    """Profitability index = 1 + NPV / |PV of investments| (investments = negative cash flows).

    Args:
        cash_flows: cash flow per period, first at t = 0.
        rate: annual discount rate, fraction.
        periods_per_year: 1 annual, 12 monthly.
    """
    cf = _arr(cash_flows)
    df = np.asarray(discount_factors(len(cf), rate, periods_per_year))
    inv = -np.sum(np.minimum(cf, 0.0) * df)
    return float(1.0 + npv(cf, rate, periods_per_year) / inv) if inv > 0 else math.inf


# ---------------------------------------------------------------- production profile
def monthly_volumes_from_arps(qi: float, Di_annual_nominal: float, b: float, months: int) -> list[float]:
    """Monthly volumes from an Arps decline (exact difference of cumulative).

    Args:
        qi: initial rate per day (bbl/d or Mscf/d).
        Di_annual_nominal: initial nominal decline, 1/year.
        b: Arps exponent.
        months: number of months.

    Returns:
        volume produced in each month (rate unit × days).
    """
    from ..production.decline import arps_cumulative

    di = Di_annual_nominal / 365.25
    days = np.arange(months + 1) * 365.25 / 12.0
    cum = np.array([arps_cumulative(float(t), qi, di, b) for t in days])
    return np.diff(cum).tolist()


# ---------------------------------------------------------------- well cash flow
def well_cashflow(oil_bbl: list[float], gas_mscf: list[float] | None = None, water_bbl: list[float] | None = None,
                  oil_price: float = 70.0, gas_price: float = 3.0, ngl_yield_bbl_per_mmscf: float = 0.0,
                  ngl_price_fraction_of_oil: float = 0.35, working_interest: float = 1.0,
                  net_revenue_interest: float = 0.80, severance_tax_oil: float = 0.046,
                  severance_tax_gas: float = 0.075, ad_valorem_tax: float = 0.0,
                  fixed_opex_per_month: float = 8000.0, variable_opex_per_boe: float = 6.0,
                  water_disposal_per_bbl: float = 1.0, capex: float = 8_000_000.0, abandonment_cost: float = 0.0,
                  price_escalation_annual: float = 0.0, cost_escalation_annual: float = 0.0,
                  discount_rate: float = 0.10, economic_limit: bool = True) -> dict:
    """Monthly before-tax cash flow of a well with working interest (WI) and
    net revenue interest (NRI).

    Revenue = NRI × (oil × oil price + gas × gas price + NGL × NGL price)
    Taxes   = severance on revenue (oil and gas rates) + ad valorem on revenue after severance
    Costs   = WI × (fixed opex + variable opex × BOE + water disposal)
    Capex at month 0 (WI share), abandonment cost in the last producing month.
    With ``economic_limit`` the well is shut in after the last month with
    positive operating cash flow.

    Args:
        oil_bbl: oil volume per month, bbl (gross, 8/8ths).
        gas_mscf: gas volume per month, Mscf (default zeros).
        water_bbl: water volume per month, bbl (default zeros).
        oil_price: oil price, $/bbl (scalar, or list per month).
        gas_price: gas price, $/Mscf (scalar or list).
        ngl_yield_bbl_per_mmscf: NGL recovered per MMscf of gas.
        ngl_price_fraction_of_oil: NGL price as a fraction of the oil price.
        working_interest: WI, fraction of costs paid.
        net_revenue_interest: NRI, fraction of revenue received.
        severance_tax_oil, severance_tax_gas: severance tax rates on revenue.
        ad_valorem_tax: ad valorem tax rate on revenue after severance.
        fixed_opex_per_month: fixed lease operating expense, $/month (8/8ths).
        variable_opex_per_boe: variable opex, $/BOE (8/8ths).
        water_disposal_per_bbl: water handling cost, $/bbl.
        capex: drilling and completion cost, $ (8/8ths) at month 0.
        abandonment_cost: plugging and abandonment, $ (8/8ths) at the end.
        price_escalation_annual, cost_escalation_annual: annual escalation, fraction.
        discount_rate: annual discount rate for NPV, fraction.
        economic_limit: truncate at the economic limit.

    Returns:
        dict with monthly lists (revenue, taxes, opex, net cash flow,
        cumulative) and summary: NPV, IRR, payout (months), EUR (bbl, Mscf,
        BOE), economic life (months), profitability index, and unit costs.
    """
    oil = _arr(oil_bbl)
    n = len(oil)
    gas = np.zeros(n) if gas_mscf is None else _arr(gas_mscf, n)
    wat = np.zeros(n) if water_bbl is None else _arr(water_bbl, n)
    months = np.arange(n)
    pesc = (1 + price_escalation_annual) ** (months / 12.0)
    cesc = (1 + cost_escalation_annual) ** (months / 12.0)
    po = _arr(oil_price, n) * pesc
    pg = _arr(gas_price, n) * pesc
    ngl = gas / 1000.0 * ngl_yield_bbl_per_mmscf
    rev_gross = oil * po + gas * pg + ngl * po * ngl_price_fraction_of_oil
    rev_net = net_revenue_interest * rev_gross
    sev = net_revenue_interest * (oil * po * severance_tax_oil + (gas * pg + ngl * po * ngl_price_fraction_of_oil)
                                  * severance_tax_gas)
    adv = (rev_net - sev) * ad_valorem_tax
    boe = oil + ngl + gas * BOE_PER_MSCF
    opex = working_interest * cesc * (fixed_opex_per_month + variable_opex_per_boe * boe + water_disposal_per_bbl * wat)
    op_cf = rev_net - sev - adv - opex

    life = n
    if economic_limit:
        pos = np.where(op_cf > 0)[0]
        life = int(pos[-1]) + 1 if len(pos) else 0
    keep = months < life
    op_cf = np.where(keep, op_cf, 0.0)
    cf = np.concatenate([[-working_interest * capex], op_cf])
    if life > 0:
        cf[life] -= working_interest * abandonment_cost * cesc[life - 1]
    cum = np.cumsum(cf)
    df = np.asarray(discount_factors(len(cf), discount_rate, 12, mid_period=True))
    eur_oil = float(oil[keep].sum())
    eur_gas = float(gas[keep].sum())
    eur_boe = float(boe[keep].sum())
    return {
        "month": list(range(len(cf))),
        "revenue_net": [0.0] + np.where(keep, rev_net, 0.0).tolist(),
        "taxes": [0.0] + np.where(keep, sev + adv, 0.0).tolist(),
        "opex": [0.0] + np.where(keep, opex, 0.0).tolist(),
        "net_cash_flow": cf.tolist(),
        "cumulative_cash_flow": cum.tolist(),
        "summary": {
            "NPV": float(np.sum(cf * df)),
            "IRR_annual": irr(cf, 12),
            "payout_months": payout_period(cf),
            "economic_life_months": life,
            "EUR_oil_bbl": eur_oil, "EUR_gas_mscf": eur_gas, "EUR_boe": eur_boe,
            "undiscounted_net_cash": float(cf.sum()),
            "profitability_index": profitability_index(cf, discount_rate, 12),
            "finding_and_development_cost_per_boe": (capex / eur_boe) if eur_boe else math.inf,
            "discount_rate": discount_rate,
        },
    }


def breakeven_oil_price(oil_bbl: list[float], gas_mscf: list[float] | None = None, target_npv: float = 0.0,
                        low: float = 1.0, high: float = 500.0, options: dict | None = None) -> float | None:
    """Flat oil price at which the well's NPV equals ``target_npv`` (default 0),
    holding every other input of :func:`well_cashflow` fixed. Gas price stays
    as given. Returns None if no price in [low, high] reaches the target.

    Args:
        oil_bbl, gas_mscf: monthly volumes, as in :func:`well_cashflow`.
        target_npv: NPV to reach, $.
        low, high: search range for the oil price, $/bbl.
        options: any other :func:`well_cashflow` arguments, as a dict
            for example ``{"capex": 9e6}``.
    """
    cashflow_kwargs = dict(options or {})
    cashflow_kwargs.pop("oil_price", None)

    def f(p):
        return well_cashflow(oil_bbl, gas_mscf, oil_price=p, **cashflow_kwargs)["summary"]["NPV"] - target_npv

    fl, fh = f(low), f(high)
    if fl * fh > 0:
        return None
    return float(brentq(f, low, high, xtol=0.01))


def cashflow_tornado(oil_bbl: list[float], gas_mscf: list[float] | None = None, change: float = 0.2,
                     variables: list[str] | None = None, options: dict | None = None) -> dict:
    """Tornado sensitivity of NPV to ± ``change`` (fraction) in selected inputs.

    Variables may be any numeric :func:`well_cashflow` argument (e.g.
    ``oil_price``, ``gas_price``, ``capex``, ``fixed_opex_per_month``,
    ``variable_opex_per_boe``, ``net_revenue_interest``) plus ``volume``, which
    scales oil and gas together.

    Args:
        oil_bbl: oil volume per month, bbl.
        gas_mscf: gas volume per month, Mscf.
        change: relative change applied low and high, fraction (0.2 = ±20%).
        variables: inputs to vary (default oil_price, volume, capex and opex).
        options: other :func:`well_cashflow` arguments held fixed, as a dict.

    Returns:
        dict with ``base_NPV``, ``change`` and ``bars``; each bar holds
        ``variable``, ``NPV_low``, ``NPV_high`` and ``swing``, sorted by swing,
        largest first.
    """
    cashflow_kwargs = dict(options or {})
    variables = variables or ["oil_price", "volume", "capex", "fixed_opex_per_month", "variable_opex_per_boe"]
    defaults = dict(oil_price=70.0, gas_price=3.0, capex=8_000_000.0, fixed_opex_per_month=8000.0,
                    variable_opex_per_boe=6.0, net_revenue_interest=0.80)
    base_kwargs = {**defaults, **cashflow_kwargs}
    oil = _arr(oil_bbl)
    gas = None if gas_mscf is None else _arr(gas_mscf)

    def run(oil_v, gas_v, kw):
        return well_cashflow(oil_v, gas_v, **kw)["summary"]["NPV"]

    base = run(oil, gas, base_kwargs)
    bars = []
    for v in variables:
        out = []
        for f in (1 - change, 1 + change):
            kw = dict(base_kwargs)
            if v == "volume":
                out.append(run(oil * f, None if gas is None else gas * f, kw))
            else:
                if v not in kw:
                    raise ValueError(f"unknown variable {v!r}")
                kw[v] = kw[v] * f
                out.append(run(oil, gas, kw))
        bars.append({"variable": v, "NPV_low": out[0], "NPV_high": out[1], "swing": abs(out[1] - out[0])})
    bars.sort(key=lambda b: -b["swing"])
    return {"base_NPV": base, "change": change, "bars": bars}
