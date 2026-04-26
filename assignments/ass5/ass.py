import marimo

__generated_with = "0.19.11"
app = marimo.App(width="medium")


@app.cell
def _(mo):
    mo.md(r"""
    1. generate data from a variety of shapes (symmetric, slightly asymmetric, strongly asymmetric, bimodal ... ) and check the performance of ML estimates
    2. inspect pdf implied by MLEs and QQ plots. play with the sample size
    """)
    return


@app.cell
def _():
    horizon = 1

    conf = [0.95, 0.99, 0.999]
    ndraws = 1_000_000
    return


@app.cell
def _():
    import numpy as np
    import pandas as pd 
    from scipy.stats import t

    n = 10_000 
    m1 = 0 
    m2 = -1.5
    v1 = 1
    v2 = 4
    df1 = 8
    df2 = 8
    prob = 0.7
    x1 = np.sqrt(v1) * np.random.standard_t(df=df1, size=n) + m1 
    x2 = np.sqrt(v2) * np.random.standard_t(df=df2, size=n) + m2 
    x = x1 * np.random.uniform(0, 1, size=n) < prob 
    return df1, df2, np, t, x


@app.cell
def _(np, t, x):
    def pdf_student(x, m, v, df):
        s = np.sqrt(v)
        y = (x - m) / s 
        p = t.pdf(y, df=df) / s 
        return p 

    def minus_log_pdf_mt1(m1, m2, v1, v2, prob, df1, df2):
        pdf1 = t.pdf(x, df=df1, loc=m1, scale=v1)
        pdf2 = t.pdf(x, df=df2, loc=m2, scale=v2)
        pdf_mt = prob * pdf1 + (1 - prob) * pdf2 
        return -np.sum(np.log(pdf_mt))

    def minus_log_pdf_mt2(m1, m2, logv1, logv2, logitprob, logdf1, logdf2):
        v1 = np.exp(logv1)
        v2 = np.exp(logv2)
        prob = np.exp(logitprob) / (1 + np.exp(logitprob))
        df1 = np.exp(logdf1)
        df2 = np.exp(logdf2)
        pdf_mt = prob * pdf_student(x, m1, v1, df1) + (1 - prob) * pdf_student(x, m2, v2, df2)
        return -np.sum(np.log(pdf_mt))

    return


@app.cell
def _(np):
    def make_named_list(p): 
        named_dict = {}
        named_dict['m1'] = float(p[0])
        named_dict['m2'] = float(p[1])
        named_dict['logv1'] = float(p[2])
        named_dict['logv2'] = float(p[3])
        named_dict['logitprob'] = float(p[4])
        named_dict['logdf1'] = float(p[5])
        named_dict['logdf2'] = float(p[6])
        return named_dict

    def fuck(p):
        return np.sum(p**2)

    return fuck, make_named_list


@app.cell
def _(df1, df2, fuck, make_named_list, np, x):
    from scipy.optimize import minimize
    mean1 = np.mean(x)
    mean2 = mean1 
    v1 = np.var(x) * 0.5
    v2 = v1 * 4
    prob = 0.8
    _df1 = 7
    _df2 = 7 

    param0 = make_named_list([mean1, mean2, np.log(v1), np.log(v2), np.log(prob/(1 - prob)), np.log(df1), np.log(df2)])

    options = {'ftol' : 1e-5}
    optimization_result = minimize(
        fun=fuck,
        x0=param0,
        method='BFGS',
        options=options 
    )
    param_MLE = optimization_result.x
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
