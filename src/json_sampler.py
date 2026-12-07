"""Constrain MLX greedy decoding to the measurement response grammar."""

import regex

# Array rows keep the constrained response small for full article tables.
STRING = r'"(?:[^"\\\x00-\x1f]|\\(?:["\\/bfnrt]|u[0-9a-fA-F]{4}))*"'
ROW = (
    r"\[\s*"
    + r"\s*,\s*".join(
        [r"[1-9][0-9]*", r'"(?:IC50|CC50)"', STRING, STRING, STRING, STRING]
    )
    + r"\s*\]"
)
GRAMMAR = regex.compile(
    r'\s*\{\s*"verdict"\s*:\s*"(?:measurements|no_data|uncertain)"\s*,\s*"rows"\s*:\s*\[\s*(?:'
    + ROW
    + r"(?:\s*,\s*"
    + ROW
    + r")*)?\s*\]\s*\}"
)


def decision_grammar(endpoints):
    """Match one null or extraction decision for each supplied source slot."""
    encoded = []
    limited_string = STRING.replace("*", "{0,160}")
    for options in endpoints:
        endpoint = r'"(?:' + "|".join(sorted(options)) + r')"'
        decision = (
            r"\[\s*" + r"\s*,\s*".join([endpoint, *([limited_string] * 4)]) + r"\s*\]"
        )
        encoded.append(r"(?:null|" + decision + ")")
    return decisions_grammar(encoded)


def column_decision_grammar(groups, *, cite_cells=False):
    encoded = []
    text = STRING.replace("*", "{0,80}")
    for index, (options, prose) in enumerate(groups, 1):
        fields = [
            f'"G{index}"',
            r'"(?:' + "|".join(sorted(options)) + r')"',
            text,
            text,
        ]
        if prose:
            fields.append(text)
        if cite_cells:
            fields.append(r'"(?:|L[1-9][0-9]*)"')
        encoded.append(r"(?:null|\[\s*" + r"\s*,\s*".join(fields) + r"\s*\])")
    return decisions_grammar(encoded)


def paired_column_grammar(groups):
    baseline = column_decision_grammar(groups).pattern.strip()
    evidence = column_decision_grammar(groups, cite_cells=True).pattern.strip()
    return regex.compile(r"\s*\[\s*" + baseline + r"\s*,\s*" + evidence + r"\s*\]\s*")


def decisions_grammar(encoded):
    return regex.compile(
        r'\s*\{\s*"verdict"\s*:\s*"(?:measurements|no_data|uncertain)"\s*,\s*"decisions"\s*:\s*\[\s*'
        + r"\s*,\s*".join(encoded)
        + r"\s*\]\s*\}"
    )


class JsonSampler:
    def __init__(self, tokenizer, grammar):
        self.tokenizer = tokenizer
        self.grammar = grammar
        self.special = set(tokenizer.all_special_ids) | set(tokenizer.eos_token_ids)
        self.prefix = ""
        self.pieces = {}

    def accept(self, token):
        if token in self.special:
            return False
        if token not in self.pieces:
            self.pieces[token] = self.tokenizer.decode(
                [token], clean_up_tokenization_spaces=False
            )
        piece = self.pieces[token]
        if not piece or (
            piece.isspace() and (len(piece) > 1 or self.prefix.endswith((" ", "\n")))
        ):
            return False
        candidate = self.prefix + piece
        if self.grammar.fullmatch(candidate, partial=True):
            self.prefix = candidate
            return True
        return False

    def __call__(self, logits):
        import mlx.core as mx

        if self.grammar.fullmatch(self.prefix):
            return mx.array([min(self.tokenizer.eos_token_ids)])
        top = mx.argmax(logits, axis=-1).item()
        if self.accept(top):
            return mx.array([top])
        for token in mx.argsort(-logits, axis=-1)[0].tolist():
            if token != top and self.accept(token):
                return mx.array([token])
        raise ValueError("No continuation matches the JSON schema.")
