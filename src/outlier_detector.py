import os
import pandas
from scipy.stats import normaltest,shapiro,iqr
import numpy
from sklearn.preprocessing import PowerTransformer


def check_normality(data):
    #res = shapiro(data)
    res = normaltest(data)
    print (res.statistic,res.pvalue)


def get_interQartileRange(data):
    k = 1.5
    Q1 = numpy.percentile(numpy.array(data),25)
    Q3 = numpy.percentile(numpy.array(data),75) 
    IQR = iqr(numpy.array(data))
    outliers = [d for d in data if (d>Q3+k*IQR) or (d<Q1-k*IQR)]    
    return outliers

def run(column_data):
    ou = []
    data = list(column_data.dropna())
    try:
        ou = get_interQartileRange(data)
    except:
        return ou
    return ou
