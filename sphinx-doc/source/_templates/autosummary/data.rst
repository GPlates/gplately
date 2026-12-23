{# A data stub, as autosummary's base.rst writes one, but without the value of a filename
   constant (gplately.PRESENT_DAY_PASSIVE_MARGINS_FILENAME, say): that is wherever GPlately was
   installed when the docs were built. -#}
{{ fullname | escape | underline }}

.. currentmodule:: {{ module }}

.. autodata:: {{ objname }}
{% if objname.endswith("_FILENAME") %}   :no-value:
{% endif %}
