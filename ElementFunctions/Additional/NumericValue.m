function Value = NumericValue(Expression, Symbols, SymbolValues)
    persistent StoredSymbols StoredValues
    if nargin == 3
        StoredSymbols = Symbols;
        StoredValues  = SymbolValues;
        Value = [];
        return
    end
    if isa(Expression,'casadi.SX')
        EvaluationFunction = casadi.Function('NumericValue', {StoredSymbols}, {Expression});
        Value = full(EvaluationFunction(StoredValues));
    else
        Value = Expression;
    end
end