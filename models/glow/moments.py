"""Original, explicitly conditional reconstruction of finite-bin electron spectra."""
import math
_EV_J=1.602176634e-19


def reconstruct(centres_ev,widths_ev,components,band_ev=(30.,30000.)):
    """Match hemispheric energy/number moments on the supplied native grid.

    Components contain energy_w_m2, number_m2_s and an explicit shape:
    maxwellian or monoenergetic. This is not a measured spectrum or a unique
    inversion. Maxwellian energy scale is fitted on the finite supported grid.
    A monoenergetic line is split between adjacent centres to preserve both
    moments, rather than silently rounding the energy.
    """
    e=[float(x) for x in centres_ev];w=[float(x) for x in widths_ev]
    if len(e)!=len(w) or len(e)<2 or any(not math.isfinite(x) or x<=0 for x in e+w):raise ValueError('invalid native grid')
    if any(a>=b for a,b in zip(e,e[1:])):raise ValueError('energy centres must increase')
    lo,hi=map(float,band_ev)
    if not 0<lo<hi:raise ValueError('invalid reconstruction band')
    ids=[i for i,(a,b) in enumerate(zip(e,w)) if a-b/2>=lo and a+b/2<=hi]
    if len(ids)<2:raise ValueError('insufficient complete native bins in requested band')
    total=[0.]*len(e);power=number=0.;details=[]
    for component in components:
        q=component['energy_w_m2'];n=component['number_m2_s'];shape=component['shape']
        if any(isinstance(x,bool) or not math.isfinite(x) or x<0 for x in (q,n)):raise ValueError('invalid moments')
        if shape not in ('maxwellian','monoenergetic'):raise ValueError('explicit supported spectral shape required')
        if q==0 and n==0:continue
        if q==0 or n==0:raise ValueError('energy and number moments must be jointly positive')
        mean=q/(n*_EV_J)
        if not e[ids[0]]<=mean<=e[ids[-1]]:raise ValueError('mean energy outside represented band')
        phi=[0.]*len(e);scale=None
        if shape=='monoenergetic':
            k=next((j for j in range(len(ids)-1) if e[ids[j]]<=mean<=e[ids[j+1]]),None)
            if k is None:raise ValueError('cannot bracket monoenergetic moment')
            a,b=ids[k:k+2];f=(mean-e[a])/(e[b]-e[a])
            phi[a]=n*(1-f)/(1e4*w[a]);phi[b]=n*f/(1e4*w[b])
        else:
            def density(scale):
                log=[math.log(e[i])-e[i]/scale for i in ids];top=max(log)
                raw=[math.exp(x-top) for x in log]
                norm=sum(a*w[i] for a,i in zip(raw,ids))
                return raw,norm,sum(a*w[i]*e[i] for a,i in zip(raw,ids))/norm
            left=e[ids[0]]*1e-6;right=e[ids[-1]]*1e6
            if not density(left)[2]<=mean<=density(right)[2]:raise ValueError('moments do not admit a finite-band positive Maxwellian scale')
            for _ in range(100):
                mid=math.sqrt(left*right)
                if density(mid)[2]<mean:left=mid
                else:right=mid
            scale=math.sqrt(left*right);raw,norm,_=density(scale)
            for i,a in zip(ids,raw):phi[i]=n*a/(1e4*norm)
        total=[a+b for a,b in zip(total,phi)];power+=q;number+=n
        details.append({'component':component.get('component'),'shape':shape,'target_mean_ev':mean,
                        'fitted_energy_scale_ev':scale,'energy_w_m2':q,'number_m2_s':n})
    represented_q=sum(a*b*c for a,b,c in zip(total,e,w))*_EV_J*1e4
    represented_n=sum(a*b for a,b in zip(total,w))*1e4
    if not math.isclose(represented_q,power,rel_tol=2e-10,abs_tol=0.) or not math.isclose(represented_n,number,rel_tol=2e-10,abs_tol=0.):raise ValueError('moment reconstruction failed conservation')
    return {'native_number_flux_cm2_s_ev':total,'native_centres_ev':e,'native_widths_ev':w,
            'source_power_w_m2':power,'native_power_w_m2':represented_q,'source_number_m2_s':number,
            'native_number_m2_s':represented_n,'band_ev':[lo,hi],
            'relative_rebin_residual':(represented_q-power)/power if power else 0.,
            'outside_band':'assumed zero precipitation','reconstruction':'finite-bin conditional moment match',
            'components':details}
