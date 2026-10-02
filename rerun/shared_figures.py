from manuscript import task,refresh
for stem in ['cell_type_proportions','ternary_illustration','locuszoom_tracks']:
    if not task('shared',stem):raise RuntimeError(stem)
    refresh()
