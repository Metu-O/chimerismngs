import ast
import os
import json
import pandas as pd

class GenerateReport(object):
    def __init__(self, runParameters):
        self.runParameters = runParameters
    # ------------------------------------------------------------------ #
    #  INITIALIZE                                                          #
    # ------------------------------------------------------------------ #
    def initialize(self):
        self.TestsOrdered = self.runParameters['report']['metadata']['tests_ordered']
        zygosity_type = self.runParameters['report']['results'].get('zygosity_type', '')

        zygosity_mapping = {
            'Dizygotic Triplet':                 'dizygotic_triplet',
            'Monozygotic Triplet':               'monozygotic_triplet',
            'Mix Monozygotic/Dizygotic Triplet': 'mix_triplet',
            'Dizygotic Twins':                   'dizygotic_twins',
            'Monozygotic Twins':                 'monozygotic_twins',
        }

        tests_mapping = {
            'CHPCO':    'CHPCO_multi' if self.runParameters['report']['results'].get('donor2') else 'CHPCO_single',
            'LSC33':    'LSC33_multi' if self.runParameters['report']['results'].get('donor2') else 'LSC33_single',
            'LSC03':    'LSC03_multi' if self.runParameters['report']['results'].get('donor2') else 'LSC03_single',
            'ZYGOSITY': zygosity_mapping.get(zygosity_type, None),
        }

        if self.TestsOrdered in tests_mapping:
            self.TestsOrdered = tests_mapping[self.TestsOrdered]

        self.Report = []
        self.Template = self.runParameters['local_db']['report_templates']
        self.Template = self.Template[self.Template['tests_ordered'] == self.TestsOrdered]
        self.fields_mapping = json.loads(self.Template['fields_mapping'].values[0])
        self.result_header = self.Template['result'].values[0]
        self.header = self.Template['header'].values[0]

    # ------------------------------------------------------------------ #
    #  HELPERS                                                             #
    # ------------------------------------------------------------------ #
    def get_blank(self, step):
        if step.lower() != 'blank':
            return
        if self.Report and self.Report[-1] == '':
            return
        self.Report.append('')

    def _get_sample_info(self):
        """Return (role, full_name, order_id) for the currently loaded sample."""
        metadata   = self.runParameters['report']['metadata']
        results = self.runParameters['report']['results']
        role      = results.get('current_role', '.PATIENT')
        full_name = "{} {}".format(metadata.get('first_name', ''), metadata.get('last_name', '')).strip()
        order_id  = metadata.get('order_id', '')
        return role, full_name, order_id

    def _get_baby_info(self, details):
        """Return (role, full_name) for a baby_assignments entry."""
        role      = details.get('role', '')
        full_name = "{} {}".format(details.get('first_name', ''), details.get('last_name', '')).strip()
        return role, full_name

    def _fill_result_line(self, paragraph, sample_role, sample_full_name, sample_order_id,
                           other_role, other_full_name, other_order_id):
        """Fill placeholders for a single result line.
        Template order:
          [ ] = sample_role,  ([ ]) = sample name/id,
          [ ] = other_role,   ([ ]) = other name/id
        """
        line = paragraph
        line = line.replace('[ ]', sample_role, 1)
        line = line.replace('[ ]', "{}, {}".format(sample_full_name, sample_order_id), 1)
        line = line.replace('[ ]', other_role, 1)
        line = line.replace('[ ]', "{}, {}".format(other_full_name, other_order_id), 1)
        return line

    def _fill_interpretation_line(self, paragraph, sample_role, sample_full_name, sample_order_id,
                                   other_role, other_full_name, other_order_id,
                                   different_markers, zygosity):
        """Fill placeholders for a single interpretation paragraph.
        Template order:
          [ ] = sample_role,  ([ ]) = sample name/id,
          [ ] = other_role,   ([ ]) = other name/id,
          [ ] = markers (dizygotic only),
          [ ] = sample_role,  [ ] = other_role,  ([ ]) = other name/id
        """
        line = paragraph
        line = line.replace('[ ]', sample_role, 1)
        line = line.replace('[ ]', "{}, {}".format(sample_full_name, sample_order_id), 1)
        line = line.replace('[ ]', other_role, 1)
        line = line.replace('[ ]', "{}, {}".format(other_full_name, other_order_id), 1)
        if zygosity == 'Dizygotic':
            line = line.replace('[ ]', different_markers, 1)
        line = line.replace('[ ]', sample_role, 1)
        line = line.replace('[ ]', "{}, {}".format(sample_full_name, sample_order_id), 1)
        line = line.replace('[ ]', other_role, 1)
        line = line.replace('[ ]', "{}, {}".format(other_full_name, other_order_id), 1)
        return line

    # ------------------------------------------------------------------ #
    #  ZYGOSITY RESULT                                                     #
    # ------------------------------------------------------------------ #
    def _get_zygosity_result(self, result_template, results):
        zygosity_type     = results.get('zygosity_type', '')
        baby_assignments  = results.get('baby_assignments', {})
        sample_role, sample_full_name, sample_order_id = self._get_sample_info()
        paragraphs   = [p.strip() for p in result_template.split('\n') if p.strip()]
        result_lines = []

        if zygosity_type in ['Monozygotic Triplet', 'Dizygotic Triplet',
                              'Monozygotic Twins',  'Dizygotic Twins']:
            for paragraph, (other_order_id, details) in zip(paragraphs, baby_assignments.items()):
                other_role, other_full_name = self._get_baby_info(details)
                result_lines.append(
                    self._fill_result_line(paragraph, sample_role, sample_full_name, sample_order_id,
                                           other_role, other_full_name, other_order_id)
                )

        elif zygosity_type == 'Mix Monozygotic/Dizygotic Triplet':
            for paragraph in paragraphs:
                for other_order_id, details in baby_assignments.items():
                    other_role, other_full_name = self._get_baby_info(details)
                    zygosity = details.get('zygosity', '')
                    if (zygosity == 'Monozygotic' and 'monozygotic' in paragraph.lower()) or \
                       (zygosity == 'Dizygotic'   and 'dizygotic'   in paragraph.lower()):
                        result_lines.append(
                            self._fill_result_line(paragraph, sample_role, sample_full_name, sample_order_id,
                                                   other_role, other_full_name, other_order_id)
                        )
                        break

        return "\n".join(result_lines)

    # ------------------------------------------------------------------ #
    #  ZYGOSITY INTERPRETATION                                             #
    # ------------------------------------------------------------------ #
    def _get_zygosity_interpretation(self, interpretation_template, different_markers):
        zygosity_type    = self.runParameters['report']['results'].get('zygosity_type', '')
        baby_assignments = self.runParameters['report']['results'].get('baby_assignments', {})
        sample_role, sample_full_name, sample_order_id = self._get_sample_info()
        paragraphs           = [p.strip() for p in interpretation_template.split('\n\n') if p.strip()]
        interpretation_lines = []

        if zygosity_type in ['Monozygotic Triplet', 'Dizygotic Triplet',
                              'Monozygotic Twins',  'Dizygotic Twins']:
            for paragraph, (other_order_id, details) in zip(paragraphs, baby_assignments.items()):
                other_role, other_full_name = self._get_baby_info(details)
                zygosity = details.get('zygosity', '')
                interpretation_lines.append(
                    self._fill_interpretation_line(
                        paragraph, sample_role, sample_full_name, sample_order_id,
                        other_role, other_full_name, other_order_id,
                        different_markers, zygosity
                    )
                )

        elif zygosity_type == 'Mix Monozygotic/Dizygotic Triplet':
            for paragraph in paragraphs:
                for other_order_id, details in baby_assignments.items():
                    other_role, other_full_name = self._get_baby_info(details)
                    zygosity = details.get('zygosity', '')
                    if (zygosity == 'Monozygotic' and 'monozygotic' in paragraph.lower()) or \
                       (zygosity == 'Dizygotic'   and 'dizygotic'   in paragraph.lower()):
                        interpretation_lines.append(
                            self._fill_interpretation_line(
                                paragraph, sample_role, sample_full_name, sample_order_id,
                                other_role, other_full_name, other_order_id,
                                different_markers, zygosity
                            )
                        )
                        break

        return "\n\n".join(interpretation_lines)

    # ------------------------------------------------------------------ #
    #  GET FIELD VALUE                                                     #
    # ------------------------------------------------------------------ #
    def get_field_value(self, field):
        if field == "interpretation":
            interpretation_template = self.Template['interpretation'].values[0]
            markers           = self.runParameters['report']['results'].get('informative', '')
            different_markers = self.runParameters['report']['results'].get('markers', '')
            sd                = self.runParameters['report']['results'].get('sd', '')
            sptype            = self.runParameters['report']['metadata'].get('specimen_type', '')
            donor1_firstname  = self.runParameters['report']['metadata'].get('donor1_firstname', '')
            donor1_lastname   = self.runParameters['report']['metadata'].get('donor1_lastname', '')
            zygosity_type     = self.runParameters['report']['results'].get('zygosity_type', '')

            if zygosity_type in ['Monozygotic Triplet', 'Dizygotic Triplet',
                                  'Monozygotic Twins',  'Dizygotic Twins',
                                  'Mix Monozygotic/Dizygotic Triplet']:
                return self._get_zygosity_interpretation(interpretation_template, different_markers)

            # All other interpretation types
            interpretation = interpretation_template.replace("[ ]", "{}".format(markers), 1)
            interpretation = interpretation.replace("[ ]", "{}".format(sptype), 1)
            interpretation = interpretation.replace("[ ]", "{}".format(sd), 1)
            if 'Donor1 ID' in interpretation_template and 'Donor2 ID' in interpretation_template:
                donor2_firstname = self.runParameters['report']['metadata'].get('donor2_firstname', '')
                donor2_lastname  = self.runParameters['report']['metadata'].get('donor2_lastname', '')
                interpretation = interpretation.replace('[ ]', '{} {}'.format(donor1_firstname, donor1_lastname), 1)
                interpretation = interpretation.replace('[ ]', '{} {}'.format(donor2_firstname, donor2_lastname), 1)
            elif 'Donor ID':
                interpretation = interpretation.replace('[ ]', '{} {}'.format(donor1_firstname, donor1_lastname), 1)
            return interpretation

        elif field == "disclaimer":
            return self.Template['disclaimer'].values[0]

        elif field == "methodology":
            return self.Template['methodology'].values[0]

        elif field == "result":
            result_template = self.Template['result'].values[0]
            results         = self.runParameters['report']['results']
            zygosity_type   = results.get('zygosity_type', '')

            if zygosity_type in ['Monozygotic Triplet', 'Dizygotic Triplet',
                                  'Monozygotic Twins',  'Dizygotic Twins',
                                  'Mix Monozygotic/Dizygotic Triplet']:
                return self._get_zygosity_result(result_template, results)

            # All other result types
            if 'Donor1 Mean' in result_template and 'Donor2 Mean' in result_template:
                result_filled = result_template.replace('[ ]', '{}'.format(results.get('donor1', '')), 1)
                result_filled = result_filled.replace('[ ]', '{}'.format(results.get('donor2', '')), 1)
                result_filled = result_filled.replace('[ ]', '{}'.format(results.get('recipient', '')), 1)
            elif 'Donor Mean' in result_template and 'Recipient Mean' in result_template:
                result_filled = result_template.replace('[ ]', '{}'.format(results.get('donor1', '')), 1)
                result_filled = result_filled.replace('[ ]', '{}'.format(results.get('recipient', '')), 1)
            else:
                result_filled = result_template
            return result_filled

        elif field == "patient_name":
            first_name  = self.runParameters['report']['metadata'].get('first_name', '')
            middle_name = self.runParameters['report']['metadata'].get('middle_initial', '')
            last_name   = self.runParameters['report']['metadata'].get('last_name', '')
            return "{}, {} {}".format(last_name, first_name, middle_name).strip()

        else:
            return self.runParameters['report']['metadata'].get(field, '')

    # ------------------------------------------------------------------ #
    #  RUN                                                                 #
    # ------------------------------------------------------------------ #
    def run(self):
        self.initialize()
        self.Report.append(self.header)
        self.Report.append('')

        ordered_fields = ast.literal_eval(self.Template['fields'].values[0])

        for field in ordered_fields:
            heading = self.fields_mapping.get(field, '')
            self.get_blank(heading)
            if heading:
                value = self.get_field_value(field)
                if value:
                    if field in ordered_fields[:4]:
                        self.Report.append("{} {}".format(heading, value))
                    else:
                        self.Report.append(heading)
                        self.Report.append(value)
                    self.Report.append('')

        with open(self.runParameters['report_file'], 'w') as file:
            for line in self.Report:
                file.write(line + "\n")